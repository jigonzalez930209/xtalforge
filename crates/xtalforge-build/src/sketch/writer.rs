//! Depth-first SMILES emission for a sketch.

use std::collections::BTreeMap;

use xtalforge_core::Error;

use super::{Sketch, SketchAtom};
use crate::smiles::{Ligand, canonical_ligands, ligand_parity};

/// Bond symbol accepted by the parser and writer.
pub(super) fn bond_symbol(order: f64, direction: Option<bool>) -> Result<&'static str, Error> {
    if let Some(direction) = direction {
        return Ok(if direction { "/" } else { "\\" });
    }
    if (order - 1.0).abs() < 1e-9 {
        Ok("")
    } else if (order - 1.5).abs() < 1e-9 {
        Ok(":")
    } else if (order - 2.0).abs() < 1e-9 {
        Ok("=")
    } else if (order - 3.0).abs() < 1e-9 {
        Ok("#")
    } else {
        Err(Error::InvalidInput(format!(
            "SMILES cannot express bond order {order}"
        )))
    }
}

/// Depth-first spanning tree plus the edges that close rings.
pub(super) struct Tree {
    roots: Vec<usize>,
    parent: Vec<Option<usize>>,
    children: Vec<Vec<(usize, f64, Option<bool>)>>,
    openings: Vec<Vec<(usize, usize)>>,
    closings: Vec<Vec<usize>>,
}

impl Tree {
    pub(super) fn new(sketch: &Sketch) -> Result<Self, Error> {
        let count = sketch.atoms.len();
        let mut adjacency: Vec<Vec<(usize, usize)>> = vec![Vec::new(); count];
        for (index, bond) in sketch.bonds.iter().enumerate() {
            if let Some(list) = adjacency.get_mut(bond.a) {
                list.push((bond.b, index));
            }
            if let Some(list) = adjacency.get_mut(bond.b) {
                list.push((bond.a, index));
            }
        }
        let mut visited = vec![false; count];
        let mut parent = vec![None; count];
        let mut depth = vec![0_usize; count];
        let mut children: Vec<Vec<(usize, f64, Option<bool>)>> = vec![Vec::new(); count];
        let mut seen_edge = vec![false; sketch.bonds.len()];
        let mut roots = Vec::new();
        let mut rings = Vec::new();
        for root in 0..count {
            if visited.get(root).copied().unwrap_or(true) {
                continue;
            }
            roots.push(root);
            if let Some(slot) = visited.get_mut(root) {
                *slot = true;
            }
            let mut stack = vec![(root, 0_usize)];
            while let Some((atom, next)) = stack.last_mut() {
                let current = *atom;
                let list = adjacency.get(current).map(Vec::as_slice).unwrap_or(&[]);
                if *next >= list.len() {
                    stack.pop();
                    continue;
                }
                let Some((neighbour, edge)) = list.get(*next).copied() else {
                    stack.pop();
                    continue;
                };
                *next += 1;
                if parent.get(current).copied().flatten() == Some(neighbour) {
                    continue;
                }
                let order = sketch.bonds.get(edge).map(|bond| bond.order).unwrap_or(1.0);
                if visited.get(neighbour).copied().unwrap_or(true) {
                    if seen_edge.get(edge).copied().unwrap_or(true) {
                        continue;
                    }
                    if let Some(slot) = seen_edge.get_mut(edge) {
                        *slot = true;
                    }
                    let current_depth = depth.get(current).copied().unwrap_or(0);
                    let neighbour_depth = depth.get(neighbour).copied().unwrap_or(0);
                    if current_depth < neighbour_depth {
                        rings.push((current, neighbour, edge));
                    } else {
                        rings.push((neighbour, current, edge));
                    }
                    continue;
                }
                if let Some(slot) = seen_edge.get_mut(edge) {
                    *slot = true;
                }
                if let Some(slot) = visited.get_mut(neighbour) {
                    *slot = true;
                }
                let next_depth = depth.get(current).copied().unwrap_or(0) + 1;
                if let Some(slot) = depth.get_mut(neighbour) {
                    *slot = next_depth;
                }
                if let Some(slot) = parent.get_mut(neighbour) {
                    *slot = Some(current);
                }
                if let Some(list) = children.get_mut(current) {
                    let direction = sketch.bonds.get(edge).and_then(|bond| bond.direction);
                    list.push((neighbour, order, direction));
                }
                stack.push((neighbour, 0));
            }
        }
        let mut openings: Vec<Vec<(usize, usize)>> = vec![Vec::new(); count];
        let mut closings: Vec<Vec<usize>> = vec![Vec::new(); count];
        for &(ancestor, descendant, edge) in &rings {
            let mut node = descendant;
            let mut guard = 0;
            while let Some(up) = parent.get(node).copied().flatten() {
                if up == ancestor {
                    break;
                }
                node = up;
                guard += 1;
                if guard > count {
                    return Err(Error::InvalidInput(
                        "the sketch graph is inconsistent".to_owned(),
                    ));
                }
            }
            if let Some(list) = openings.get_mut(ancestor) {
                list.push((node, edge));
            }
            if let Some(list) = closings.get_mut(descendant) {
                list.push(edge);
            }
        }
        for list in &mut openings {
            list.sort_unstable();
        }
        for list in &mut closings {
            list.sort_unstable();
        }
        Ok(Self {
            roots,
            parent,
            children,
            openings,
            closings,
        })
    }
}

#[derive(Clone, Copy)]
enum Action {
    Atom(usize),
    Subtree(usize),
    Open(usize, usize),
    Close(usize, usize),
    Bond(usize, usize, f64, Option<bool>),
    Text(&'static str),
}

pub(super) fn emit(sketch: &Sketch, tree: &Tree) -> Result<String, Error> {
    let mut aromatic = vec![false; sketch.atoms.len()];
    for bond in &sketch.bonds {
        if (bond.order - 1.5).abs() < 1e-9 {
            if let Some(slot) = aromatic.get_mut(bond.a) {
                *slot = true;
            }
            if let Some(slot) = aromatic.get_mut(bond.b) {
                *slot = true;
            }
        }
    }
    let mut actions = build_actions(tree);
    let orders = emitted_orders(sketch, tree);
    let markers = stereo_markers(sketch, &orders)?;
    let mut output = String::new();
    let mut open: BTreeMap<usize, String> = BTreeMap::new();
    while let Some(action) = actions.pop() {
        match action {
            Action::Text(text) => output.push_str(text),
            Action::Atom(index) => {
                let atom = sketch.atoms.get(index).ok_or_else(|| {
                    Error::InvalidInput(format!("sketch atom {index} is missing"))
                })?;
                output.push_str(&atom_symbol(
                    atom,
                    aromatic.get(index).copied().unwrap_or(false),
                    markers.get(index).copied().flatten(),
                ));
            }
            Action::Subtree(index) => expand_subtree(tree, index, &mut actions),
            Action::Bond(_, _, order, direction) => {
                output.push_str(bond_symbol(order, direction)?);
            }
            Action::Open(_, edge) => {
                let label = free_label(&open).ok_or_else(|| {
                    Error::InvalidInput("more than 99 ring closures are open at once".to_owned())
                })?;
                open.insert(edge, label.clone());
                let (order, direction) = sketch
                    .bonds
                    .get(edge)
                    .map(|bond| (bond.order, bond.direction))
                    .unwrap_or((1.0, None));
                output.push_str(bond_symbol(order, direction)?);
                output.push_str(&label);
            }
            Action::Close(_, edge) => {
                let label = open.remove(&edge).ok_or_else(|| {
                    Error::InvalidInput("a ring closure was closed twice".to_owned())
                })?;
                let (order, direction) = sketch
                    .bonds
                    .get(edge)
                    .map(|bond| (bond.order, bond.direction))
                    .unwrap_or((1.0, None));
                output.push_str(bond_symbol(order, direction)?);
                output.push_str(&label);
            }
        }
    }
    Ok(output)
}

fn expand_subtree(tree: &Tree, index: usize, actions: &mut Vec<Action>) {
    let children = tree.children.get(index).map(Vec::as_slice).unwrap_or(&[]);
    // The main child is emitted last and the branches before it, so every
    // branch attaches to this atom rather than to the main child. Ring
    // closings sit between the atom and the branches.
    if let Some((child, order, direction)) = children.first() {
        actions.push(Action::Subtree(*child));
        actions.push(Action::Bond(index, *child, *order, *direction));
        for edge in openings_for(tree, index, *child).iter().rev() {
            actions.push(Action::Open(index, *edge));
        }
    }
    for (child, order, direction) in children.iter().skip(1) {
        actions.push(Action::Text(")"));
        actions.push(Action::Subtree(*child));
        actions.push(Action::Bond(index, *child, *order, *direction));
        actions.push(Action::Text("("));
        for edge in openings_for(tree, index, *child).iter().rev() {
            actions.push(Action::Open(index, *edge));
        }
    }
    let closings = tree.closings.get(index).map(Vec::as_slice).unwrap_or(&[]);
    for edge in closings.iter().rev() {
        actions.push(Action::Close(index, *edge));
    }
    actions.push(Action::Atom(index));
}

fn build_actions(tree: &Tree) -> Vec<Action> {
    let mut actions = Vec::new();
    let mut components = Vec::new();
    for (index, root) in tree.roots.iter().enumerate() {
        if index > 0 {
            components.push(Action::Text("."));
        }
        components.push(Action::Subtree(*root));
    }
    actions.extend(components.into_iter().rev());
    actions
}

fn emitted_orders(sketch: &Sketch, tree: &Tree) -> Vec<Vec<Ligand>> {
    let count = sketch.atoms.len();
    let mut orders: Vec<Vec<Ligand>> = vec![Vec::new(); count];
    let mut stack = build_actions(tree);
    while let Some(action) = stack.pop() {
        match action {
            Action::Atom(index) => {
                let mut ligands = Vec::new();
                if let Some(parent) = tree.parent.get(index).copied().flatten() {
                    ligands.push(Ligand::Atom(parent));
                }
                if sketch
                    .atoms
                    .get(index)
                    .is_some_and(|atom| atom.hydrogens > 0)
                {
                    ligands.push(Ligand::Hydrogen);
                }
                if let Some(slot) = orders.get_mut(index) {
                    *slot = ligands;
                }
            }
            Action::Bond(owner, other, _, _) => {
                if let Some(slot) = orders.get_mut(owner) {
                    slot.push(Ligand::Atom(other));
                }
            }
            Action::Open(owner, edge) | Action::Close(owner, edge) => {
                if let Some(other) = bond_other(sketch, owner, edge)
                    && let Some(slot) = orders.get_mut(owner)
                {
                    slot.push(Ligand::Atom(other));
                }
            }
            Action::Subtree(index) => expand_subtree(tree, index, &mut stack),
            Action::Text(_) => {}
        }
    }
    orders
}

fn stereo_markers(sketch: &Sketch, orders: &[Vec<Ligand>]) -> Result<Vec<Option<bool>>, Error> {
    let mut markers = vec![None; sketch.atoms.len()];
    for (index, atom) in sketch.atoms.iter().enumerate() {
        let Some(canonical_bit) = atom.stereo else {
            continue;
        };
        let neighbours = sketch.bonds.iter().filter_map(|bond| {
            if bond.a == index {
                Some(bond.b)
            } else if bond.b == index {
                Some(bond.a)
            } else {
                None
            }
        });
        let canonical = canonical_ligands(atom.hydrogens, neighbours);
        let emitted = orders.get(index).map(Vec::as_slice).unwrap_or(&[]);
        let parity = ligand_parity(&canonical, emitted).ok_or_else(|| {
            Error::InvalidInput(format!(
                "tetrahedral ligands at atom {index} do not match the sketch graph: canonical={canonical:?} emitted={emitted:?}"
            ))
        })?;
        if let Some(slot) = markers.get_mut(index) {
            *slot = Some(canonical_bit ^ parity);
        }
    }
    Ok(markers)
}

fn bond_other(sketch: &Sketch, atom: usize, edge: usize) -> Option<usize> {
    let bond = sketch.bonds.get(edge)?;
    if bond.a == atom {
        Some(bond.b)
    } else if bond.b == atom {
        Some(bond.a)
    } else {
        None
    }
}

fn openings_for(tree: &Tree, atom: usize, child: usize) -> Vec<usize> {
    tree.openings
        .get(atom)
        .map(|list| {
            list.iter()
                .filter(|(target, _)| *target == child)
                .map(|(_, edge)| *edge)
                .collect()
        })
        .unwrap_or_default()
}

fn free_label(open: &BTreeMap<usize, String>) -> Option<String> {
    for candidate in 1..=99 {
        let label = if candidate <= 9 {
            candidate.to_string()
        } else {
            format!("%{candidate:02}")
        };
        if !open.values().any(|value| value == &label) {
            return Some(label);
        }
    }
    None
}

fn atom_symbol(atom: &SketchAtom, aromatic: bool, marker: Option<bool>) -> String {
    if atom.charge == 0
        && atom.hydrogens == 0
        && atom.isotope.is_none()
        && atom.stereo.is_none()
        && organic(&atom.element)
    {
        return if aromatic {
            atom.element.to_lowercase()
        } else {
            atom.element.clone()
        };
    }
    let mut inner = String::new();
    if let Some(isotope) = atom.isotope {
        inner.push_str(&isotope.to_string());
    }
    inner.push_str(&if aromatic {
        atom.element.to_lowercase()
    } else {
        atom.element.clone()
    });
    if let Some(double) = marker {
        inner.push_str(if double { "@@" } else { "@" });
    }
    if atom.hydrogens > 0 {
        inner.push('H');
        if atom.hydrogens > 1 {
            inner.push_str(&atom.hydrogens.to_string());
        }
    }
    let charge = match atom.charge {
        0 => String::new(),
        value if value > 0 => {
            if value == 1 {
                "+".to_owned()
            } else {
                format!("+{value}")
            }
        }
        value => {
            if value == -1 {
                "-".to_owned()
            } else {
                format!("{value}")
            }
        }
    };
    format!("[{inner}{charge}]")
}

fn organic(element: &str) -> bool {
    matches!(
        element,
        "B" | "C" | "N" | "O" | "P" | "S" | "F" | "Cl" | "Br" | "I"
    )
}
