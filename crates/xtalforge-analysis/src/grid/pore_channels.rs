//! Radical Voronoi network construction and Zeo++ channel classification
//! (Tasks 23.2.4 and 24.9.1).

use std::collections::HashMap;

use xtalforge_core::{Error, P1Cell, Structure, radical_voronoi};

use super::pore_network::{MAX_CUTOFF, MERGE_TOLERANCE, MIN_CUTOFF};

fn closed_tessellation(
    structure: &Structure,
    p1: &P1Cell,
    radii: &[f64],
) -> Result<xtalforge_core::VoronoiReport, Error> {
    let volume = p1.lattice.volume().abs();
    let matrix = p1.lattice.matrix();
    let longest = matrix.iter().map(|row| norm(*row)).fold(0.0_f64, f64::max);
    let max_radius = radii.iter().copied().fold(0.0_f64, f64::max);
    let mut cutoff = (0.5 * longest).max(MIN_CUTOFF);
    loop {
        let report = radical_voronoi(structure, cutoff, radii)?;
        let max_vertex = report
            .cells
            .iter()
            .flat_map(|cell| cell.vertices.iter())
            .map(|vertex| norm(*vertex))
            .fold(0.0_f64, f64::max);
        let needed = max_vertex + (max_vertex * max_vertex + max_radius * max_radius).sqrt();
        let volume_ok = (report.total_volume - volume).abs() <= 1e-6 * volume.max(1.0);
        if volume_ok && cutoff + 1e-9 >= needed {
            return Ok(report);
        }
        let mut next = cutoff * 1.2;
        if next < needed && needed.is_finite() {
            next = needed * 1.001;
        }
        if next <= cutoff {
            next = cutoff * 1.2;
        }
        cutoff = next;
        if cutoff > MAX_CUTOFF {
            return Err(Error::InvalidInput(format!(
                "the radical Voronoi cell did not close within {MAX_CUTOFF} Angstrom"
            )));
        }
    }
}

#[derive(Debug, Clone, Default)]
pub(super) struct EdgeMap {
    entries: Vec<((usize, usize, [i32; 3]), f64)>,
    index: HashMap<(usize, usize, [i32; 3]), usize>,
}

impl EdgeMap {
    fn new() -> Self {
        Self::default()
    }

    fn insert_min(&mut self, key: (usize, usize, [i32; 3]), radius: f64) {
        if let Some(&position) = self.index.get(&key) {
            if let Some(entry) = self.entries.get_mut(position) {
                entry.1 = entry.1.min(radius);
            }
        } else {
            self.index.insert(key, self.entries.len());
            self.entries.push((key, radius));
        }
    }

    pub(super) fn iter(&self) -> impl Iterator<Item = &((usize, usize, [i32; 3]), f64)> {
        self.entries.iter()
    }

    pub(super) fn len(&self) -> usize {
        self.entries.len()
    }
}

#[derive(Debug, Clone, Copy)]
pub(super) struct NetworkNode {
    pub(super) frac: [f64; 3],
    pub(super) radius: f64,
}

#[derive(Debug, Clone)]
pub(super) struct BuiltNetwork {
    pub(super) nodes: Vec<NetworkNode>,
    pub(super) edges: EdgeMap,
    pub(super) cell_nodes: Vec<Vec<(usize, [f64; 3])>>,
}

#[derive(Debug, Clone, Copy)]
struct Occurrence {
    node: usize,
    image: [i32; 3],
    local: [f64; 3],
}

fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    [ax + bx, ay + by, az + bz]
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    [ax - bx, ay - by, az - bz]
}

fn norm(value: [f64; 3]) -> f64 {
    let [x, y, z] = value;
    (x * x + y * y + z * z).sqrt()
}

fn distance_to_segment(point: [f64; 3], start: [f64; 3], end: [f64; 3]) -> f64 {
    let direction = sub(end, start);
    let length_squared = norm(direction).powi(2);
    if length_squared <= 1e-30 {
        return norm(sub(point, start));
    }
    let [rx, ry, rz] = sub(point, start);
    let [dx, dy, dz] = direction;
    let parameter = ((rx * dx + ry * dy + rz * dz) / length_squared).clamp(0.0, 1.0);
    norm(sub(
        point,
        add(start, [dx * parameter, dy * parameter, dz * parameter]),
    ))
}

fn wrapped_frac(frac: [f64; 3]) -> [f64; 3] {
    frac.map(|value| value.rem_euclid(1.0))
}

fn quantization_bins(p1: &P1Cell, tolerance: f64) -> [i64; 3] {
    let inverse = p1.lattice.inverse();
    let mut bins = [1_i64; 3];
    for (axis, slot) in bins.iter_mut().enumerate() {
        let mut bound = 0.0_f64;
        for row in &inverse {
            bound += row.get(axis).copied().unwrap_or(0.0).abs();
        }
        if bound > 0.0 {
            *slot = (1.0 / (bound * tolerance)).floor() as i64;
            *slot = (*slot).clamp(1, 1_000_000);
        }
    }
    bins
}

fn bin_key(frac: [f64; 3], bins: [i64; 3]) -> [i64; 3] {
    let [x, y, z] = frac;
    let [bx, by, bz] = bins;
    [
        ((x * bx as f64).floor() as i64).rem_euclid(bx),
        ((y * by as f64).floor() as i64).rem_euclid(by),
        ((z * bz as f64).floor() as i64).rem_euclid(bz),
    ]
}

fn find_or_insert_node(
    nodes: &mut Vec<NetworkNode>,
    bins: &mut HashMap<[i64; 3], Vec<usize>>,
    p1: &P1Cell,
    frac: [f64; 3],
    radius: f64,
    quantization: [i64; 3],
) -> usize {
    let key = bin_key(frac, quantization);
    let [k0, k1, k2] = key;
    let [b0, b1, b2] = quantization;
    let mut nearest: Option<(f64, usize)> = None;
    for dz in -1..=1 {
        for dy in -1..=1 {
            for dx in -1..=1 {
                let probe = [
                    (k0 + dx).rem_euclid(b0),
                    (k1 + dy).rem_euclid(b1),
                    (k2 + dz).rem_euclid(b2),
                ];
                let Some(candidates) = bins.get(&probe) else {
                    continue;
                };
                for &candidate in candidates {
                    let Some(node) = nodes.get(candidate) else {
                        continue;
                    };
                    let delta = sub(frac, node.frac);
                    let rounded = delta.map(f64::round);
                    let cartesian = p1.lattice.to_cart(sub(delta, rounded));
                    let within = cartesian
                        .iter()
                        .all(|value| value.abs() < MERGE_TOLERANCE);
                    let distance = norm(cartesian);
                    if within
                        && nearest.is_none_or(|(best, _)| distance < best)
                    {
                        nearest = Some((distance, candidate));
                    }
                }
            }
        }
    }
    if let Some((_, candidate)) = nearest {
        if let Some(node) = nodes.get_mut(candidate) {
            node.radius = node.radius.min(radius);
        }
        return candidate;
    }
    let candidate = nodes.len();
    nodes.push(NetworkNode { frac, radius });
    bins.entry(key).or_default().push(candidate);
    candidate
}

pub(super) fn build_network(
    structure: &Structure,
    p1: &P1Cell,
    atom_radii: &[f64],
) -> Result<BuiltNetwork, Error> {
    let report = closed_tessellation(structure, p1, atom_radii)?;
    let quantization = quantization_bins(p1, MERGE_TOLERANCE);
    let mut nodes = Vec::new();
    let mut bins: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let mut edges = EdgeMap::new();
    let mut cell_nodes: Vec<Vec<(usize, [f64; 3])>> = vec![Vec::new(); p1.atoms.len()];
    for cell in &report.cells {
        let Some(atom) = p1.atoms.get(cell.index) else {
            continue;
        };
        let Some(&atom_radius) = atom_radii.get(cell.index) else {
            continue;
        };
        let mut occurrences = Vec::with_capacity(cell.vertices.len());
        for vertex in &cell.vertices {
            let unwrapped = add(atom.frac, p1.lattice.to_frac(*vertex));
            let frac = wrapped_frac(unwrapped);
            let clearance = norm(*vertex) - atom_radius;
            let node =
                find_or_insert_node(&mut nodes, &mut bins, p1, frac, clearance, quantization);
            if let Some(list) = cell_nodes.get_mut(cell.index) {
                list.push((node, *vertex));
            }
            let Some(node_value) = nodes.get(node) else {
                continue;
            };
            let image = sub(unwrapped, node_value.frac).map(|value| value.round() as i32);
            occurrences.push(Some(Occurrence {
                node,
                image,
                local: *vertex,
            }));
        }
        for edge in &cell.edges {
            let [first, second] = *edge;
            let first_occ = occurrences.get(first).copied().flatten();
            let second_occ = occurrences.get(second).copied().flatten();
            let (Some(first_occ), Some(second_occ)) = (first_occ, second_occ) else {
                continue;
            };
            let clearance =
                distance_to_segment([0.0; 3], first_occ.local, second_occ.local) - atom_radius;
            let forward = [
                second_occ.image[0] - first_occ.image[0],
                second_occ.image[1] - first_occ.image[1],
                second_occ.image[2] - first_occ.image[2],
            ];
            let backward = [-forward[0], -forward[1], -forward[2]];
            for (from, to, shift) in [
                (first_occ.node, second_occ.node, forward),
                (second_occ.node, first_occ.node, backward),
            ] {
                edges.insert_min((from, to, shift), clearance);
            }
        }
    }
    if let Ok(path) = std::env::var("HA_NET_DUMP") {
        let mut text = String::new();
        for (index, node) in nodes.iter().enumerate() {
            let cart = p1.lattice.to_cart(node.frac);
            text.push_str(&format!(
                "N {index} {:.12} {:.12} {:.12} {:.12}\n",
                cart[0], cart[1], cart[2], node.radius
            ));
        }
        for ((from, to, shift), radius) in edges.iter() {
            text.push_str(&format!(
                "E {from} {to} {} {} {} {:.12}\n",
                shift[0], shift[1], shift[2], radius
            ));
        }
        let _ = std::fs::write(path, text);
    }
    Ok(BuiltNetwork {
        nodes,
        edges,
        cell_nodes,
    })
}

/// Channel classification at one probe threshold (Zeo++ `-chan`).
#[derive(Debug, Clone, PartialEq)]
pub(super) struct ChannelInfo {
    /// Node lies in a percolating channel rather than a pocket.
    pub(super) node_accessible: Vec<bool>,
    /// Largest channel dimensionality (0 for no percolating channel).
    pub(super) channel_dimension: usize,
}

/// Classifies nodes by pruning edges/nodes with clearance at most `threshold`.
pub(super) fn channel_info(network: &BuiltNetwork, threshold: f64) -> ChannelInfo {
    let count = network.nodes.len();
    let active: Vec<bool> = network
        .nodes
        .iter()
        .map(|node| node.radius > threshold)
        .collect();
    let mut adjacency: Vec<Vec<(usize, [i32; 3])>> = vec![Vec::new(); count];
    for ((from, to, shift), clearance) in network.edges.iter() {
        let from_active = active.get(*from).copied().unwrap_or(false);
        let to_active = active.get(*to).copied().unwrap_or(false);
        if *clearance > threshold
            && from_active
            && to_active
            && let Some(list) = adjacency.get_mut(*from)
        {
            list.push((*to, *shift));
        }
    }
    let mut potentials: Vec<Option<[i32; 3]>> = vec![None; count];
    let mut accessible = vec![false; count];
    let mut channel_dimension = 0usize;
    for start in 0..count {
        if !active.get(start).copied().unwrap_or(false)
            || potentials.get(start).copied().flatten().is_some()
        {
            continue;
        }
        if let Some(slot) = potentials.get_mut(start) {
            *slot = Some([0, 0, 0]);
        }
        let mut stack = vec![start];
        let mut component = Vec::new();
        let mut basis: Vec<[f64; 3]> = Vec::new();
        while let Some(node) = stack.pop() {
            component.push(node);
            let node_potential = potentials.get(node).copied().flatten().unwrap_or([0, 0, 0]);
            let edges = adjacency.get(node).cloned().unwrap_or_default();
            for (to, shift) in edges {
                let candidate = [
                    node_potential[0] + shift[0],
                    node_potential[1] + shift[1],
                    node_potential[2] + shift[2],
                ];
                let existing = potentials.get(to).copied().flatten();
                if let Some(to_potential) = existing {
                    let cycle = [
                        candidate[0] - to_potential[0],
                        candidate[1] - to_potential[1],
                        candidate[2] - to_potential[2],
                    ];
                    add_basis(&mut basis, cycle);
                } else if let Some(slot) = potentials.get_mut(to) {
                    *slot = Some(candidate);
                    stack.push(to);
                }
            }
        }
        if !basis.is_empty() {
            channel_dimension = channel_dimension.max(basis.len());
            for &node in &component {
                if let Some(slot) = accessible.get_mut(node) {
                    *slot = true;
                }
            }
        }
    }
    ChannelInfo {
        node_accessible: accessible,
        channel_dimension,
    }
}

fn add_basis(basis: &mut Vec<[f64; 3]>, vector: [i32; 3]) {
    if basis.len() >= 3 {
        return;
    }
    let [mut x, mut y, mut z] = [
        f64::from(vector[0]),
        f64::from(vector[1]),
        f64::from(vector[2]),
    ];
    for column in basis.iter() {
        let [cx, cy, cz] = *column;
        let norm_sq = cx * cx + cy * cy + cz * cz;
        if norm_sq <= 1.0e-18 {
            continue;
        }
        let factor = (x * cx + y * cy + z * cz) / norm_sq;
        x -= factor * cx;
        y -= factor * cy;
        z -= factor * cz;
    }
    if x * x + y * y + z * z > 1.0e-10 {
        basis.push([x, y, z]);
    }
}
