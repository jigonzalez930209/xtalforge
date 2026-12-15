//! SMILES graph parser (Task 6.1.1).

use serde::{Deserialize, Serialize};
use xtalforge_core::Error;

mod parsing;
mod stereo;

use parsing::{bracket_atom, organic_atom};
pub(crate) use stereo::{Ligand, canonical_ligands, ligand_parity};
use stereo::{ParsedLigand, canonical_parity, initial_ligands, resolve_ring};

/// One atom of a parsed SMILES graph.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SmilesAtom {
    /// Element symbol.
    pub element: String,
    /// Whether the atom is aromatic.
    pub aromatic: bool,
    /// Formal charge.
    pub charge: i32,
    /// Explicit hydrogen count from a bracket atom (`[nH]`, `[NH4+]`).
    pub hydrogens: u8,
    /// Isotope mass number from a bracket atom (`[2H]`, `[13C]`).
    pub isotope: Option<u16>,
    /// Canonical tetrahedral parity (hydrogen first, then sorted neighbour
    /// indices); `@`/`@@` are converted to this frame while parsing.
    pub stereo: Option<bool>,
}

/// One bond of the graph.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SmilesBond {
    /// First atom.
    pub a: usize,
    /// Second atom.
    pub b: usize,
    /// Bond order (`1`, `2`, `3` or `1.5` for aromatic).
    pub order: f64,
    /// Directional single-bond marker: `Some(true)` for `/`, `Some(false)` for `\`.
    pub direction: Option<bool>,
}

/// A parsed molecular graph.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SmilesMolecule {
    /// Atoms in parse order.
    pub atoms: Vec<SmilesAtom>,
    /// Bonds.
    pub bonds: Vec<SmilesBond>,
}

/// Parses the organic subset of SMILES into a graph.
///
/// Supports atoms `B C N O P S F Cl Br I`, aromatic lower-case atoms, branches
/// `()`, ring closures `1`-`9`, bond symbols `- = # : / \` and charge in
/// brackets (`[NH4+]`). Ring closures above nine use the `%nn` form. Isotope
/// prefixes such as `[2H]` and `[13C]` are parsed and mapped to their element;
/// the isotope label itself is not retained. Attachment points `*` and
/// `[*:n]` become the dummy species `X`, so the fragment library can be parsed
/// and embedded. A bond
/// between two aromatic atoms without an explicit symbol receives the aromatic
/// order `1.5`; explicit symbols keep their order.
/// Tetrahedral `@`/`@@` markers are converted from the SMILES neighbour order
/// (previous atom, implicit hydrogen, following tokens in occurrence order)
/// to canonical parity: implicit hydrogen first, then neighbour atom indices
/// sorted ascending. The 3D embedding (Task 6.1.2) is not implemented here.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an empty string, an unbalanced branch or
/// ring closure, or an unknown atom.
pub fn parse_smiles(text: &str) -> Result<SmilesMolecule, Error> {
    if text.trim().is_empty() {
        return Err(Error::InvalidInput("SMILES is empty".to_owned()));
    }
    let mut atoms = Vec::new();
    let mut bonds = Vec::new();
    let mut orders: Vec<Vec<ParsedLigand>> = Vec::new();
    let mut stack = Vec::new();
    let mut previous: Option<usize> = None;
    let mut rings: std::collections::BTreeMap<String, (usize, Option<bool>)> =
        std::collections::BTreeMap::new();
    let mut order = 1.0;
    let mut explicit = false;
    let mut direction = None;
    let mut characters = text.chars().peekable();
    while let Some(character) = characters.next() {
        match character {
            ' ' | '\t' => {}
            '(' => {
                let Some(current) = previous else {
                    return Err(Error::InvalidInput("branch without an atom".to_owned()));
                };
                stack.push(current);
                order = 1.0;
                explicit = false;
                direction = None;
            }
            ')' => {
                let Some(parent) = stack.pop() else {
                    return Err(Error::InvalidInput("unbalanced branch".to_owned()));
                };
                previous = Some(parent);
                order = 1.0;
                explicit = false;
                direction = None;
            }
            '-' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 1.0;
                explicit = true;
            }
            '=' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 2.0;
                explicit = true;
            }
            '#' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 3.0;
                explicit = true;
            }
            ':' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 1.5;
                explicit = true;
            }
            '/' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 1.0;
                explicit = true;
                direction = Some(true);
            }
            '\\' => {
                if explicit {
                    return Err(Error::InvalidInput("consecutive bond symbols".to_owned()));
                }
                order = 1.0;
                explicit = true;
                direction = Some(false);
            }
            '.' => {
                if previous.is_none() || !rings.is_empty() {
                    return Err(Error::InvalidInput(
                        "a component separator needs a finished component".to_owned(),
                    ));
                }
                previous = None;
                order = 1.0;
                explicit = false;
                direction = None;
            }
            '1'..='9' => {
                let Some(current) = previous else {
                    return Err(Error::InvalidInput(
                        "ring closure without an atom".to_owned(),
                    ));
                };
                ring_step(
                    character.to_string(),
                    current,
                    (order, explicit, direction),
                    &mut rings,
                    &atoms,
                    &mut bonds,
                    &mut orders,
                );
                order = 1.0;
                explicit = false;
                direction = None;
            }
            '%' => {
                let Some(first) = characters.next() else {
                    return Err(Error::InvalidInput(
                        "a percent ring closure needs two digits".to_owned(),
                    ));
                };
                let Some(second) = characters.next() else {
                    return Err(Error::InvalidInput(
                        "a percent ring closure needs two digits".to_owned(),
                    ));
                };
                if !first.is_ascii_digit() || !second.is_ascii_digit() {
                    return Err(Error::InvalidInput(
                        "a percent ring closure needs two digits".to_owned(),
                    ));
                }
                let Some(current) = previous else {
                    return Err(Error::InvalidInput(
                        "ring closure without an atom".to_owned(),
                    ));
                };
                let key = format!("%{first}{second}");
                ring_step(
                    key,
                    current,
                    (order, explicit, direction),
                    &mut rings,
                    &atoms,
                    &mut bonds,
                    &mut orders,
                );
                order = 1.0;
                explicit = false;
                direction = None;
            }
            '[' => {
                let mut inner = String::new();
                let mut closed = false;
                for next in characters.by_ref() {
                    if next == ']' {
                        closed = true;
                        break;
                    }
                    inner.push(next);
                }
                if !closed {
                    return Err(Error::InvalidInput("unclosed bracket atom".to_owned()));
                }
                let atom = bracket_atom(&inner)?;
                let index = add_atom(
                    atom,
                    previous,
                    (order, explicit, direction),
                    &mut atoms,
                    &mut bonds,
                    &mut orders,
                );
                previous = Some(index);
                order = 1.0;
                explicit = false;
                direction = None;
            }
            '*' => {
                let index = add_atom(
                    SmilesAtom {
                        element: "X".to_owned(),
                        aromatic: false,
                        charge: 0,
                        hydrogens: 0,
                        isotope: None,
                        stereo: None,
                    },
                    previous,
                    (order, explicit, direction),
                    &mut atoms,
                    &mut bonds,
                    &mut orders,
                );
                previous = Some(index);
                order = 1.0;
                explicit = false;
                direction = None;
            }
            _ => {
                let (atom, width) = organic_atom(character, &mut characters)?;
                let index = add_atom(
                    atom,
                    previous,
                    (order, explicit, direction),
                    &mut atoms,
                    &mut bonds,
                    &mut orders,
                );
                previous = Some(index);
                order = 1.0;
                explicit = false;
                direction = None;
                let _ = width;
            }
        }
    }
    if !stack.is_empty() || !rings.is_empty() {
        return Err(Error::InvalidInput(
            "unbalanced branch or ring closure".to_owned(),
        ));
    }
    if atoms.is_empty() {
        return Err(Error::InvalidInput("SMILES has no atoms".to_owned()));
    }
    for (index, atom) in atoms.iter_mut().enumerate() {
        let Some(raw) = atom.stereo else {
            continue;
        };
        let neighbours = bonds.iter().filter_map(|bond| {
            if bond.a == index {
                Some(bond.b)
            } else if bond.b == index {
                Some(bond.a)
            } else {
                None
            }
        });
        let canonical = canonical_ligands(atom.hydrogens, neighbours);
        if let Some(original) = orders.get(index)
            && let Some(parity) = canonical_parity(raw, original, &canonical)
        {
            atom.stereo = Some(parity);
        }
    }
    Ok(SmilesMolecule { atoms, bonds })
}

fn add_atom(
    atom: SmilesAtom,
    previous: Option<usize>,
    bond: (f64, bool, Option<bool>),
    atoms: &mut Vec<SmilesAtom>,
    bonds: &mut Vec<SmilesBond>,
    orders: &mut Vec<Vec<ParsedLigand>>,
) -> usize {
    let index = atoms.len();
    let (order, explicit, direction) = bond;
    let ligands = initial_ligands(previous, atom.hydrogens);
    atoms.push(atom);
    orders.push(ligands);
    if let Some(parent) = previous {
        push_bond(parent, index, order, explicit, direction, atoms, bonds);
        if let Some(list) = orders.get_mut(parent) {
            list.push(ParsedLigand::Atom(index));
        }
    }
    index
}

fn ring_step(
    key: String,
    current: usize,
    bond: (f64, bool, Option<bool>),
    rings: &mut std::collections::BTreeMap<String, (usize, Option<bool>)>,
    atoms: &[SmilesAtom],
    bonds: &mut Vec<SmilesBond>,
    orders: &mut [Vec<ParsedLigand>],
) {
    let (order, explicit, direction) = bond;
    if let Some((other, opening)) = rings.remove(&key) {
        push_bond(
            other,
            current,
            order,
            explicit,
            direction.or(opening),
            atoms,
            bonds,
        );
        resolve_ring(orders, other, &key, current);
    } else {
        rings.insert(key.clone(), (current, direction));
        if let Some(list) = orders.get_mut(current) {
            list.push(ParsedLigand::Ring(key));
        }
    }
}

fn push_bond(
    a: usize,
    b: usize,
    order: f64,
    explicit: bool,
    direction: Option<bool>,
    atoms: &[SmilesAtom],
    bonds: &mut Vec<SmilesBond>,
) {
    bonds.push(SmilesBond {
        a,
        b,
        order: inferred_order(atoms, a, b, order, explicit),
        direction,
    });
}

/// Keeps an explicit bond symbol; otherwise uses the aromatic order `1.5`
/// between two aromatic atoms.
fn inferred_order(atoms: &[SmilesAtom], a: usize, b: usize, order: f64, explicit: bool) -> f64 {
    if explicit {
        return order;
    }
    let aromatic = atoms.get(a).is_some_and(|atom| atom.aromatic)
        && atoms.get(b).is_some_and(|atom| atom.aromatic);
    if aromatic { 1.5 } else { order }
}
