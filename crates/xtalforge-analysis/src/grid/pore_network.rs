//! Radical Voronoi pore geometry matching Zeo++ `-res` (Task 23.2.4).
//!
//! Zeo++ builds a periodic power diagram from atom spheres, merges nearby
//! Voronoi vertices into network nodes and measures each node and edge by the
//! clearance from the generating atom centres. The largest free sphere is the
//! maximum bottleneck of a non-zero lattice cycle in that graph.

use std::collections::{BTreeMap, HashMap};

use serde::{Deserialize, Serialize};
use xtalforge_core::{Error, P1Cell, Structure, radical_voronoi};

/// Spheres within this Cartesian distance are one Voronoi network node,
/// matching Zeo++ 0.3 `VOR_NODE_MERGE_THRESHOLD`.
const MERGE_TOLERANCE: f64 = 0.02;
/// Smallest search cutoff tried when building the periodic tessellation.
const MIN_CUTOFF: f64 = 3.0;
/// Largest search cutoff tried before declaring the cell unbounded.
const MAX_CUTOFF: f64 = 128.0;

/// Zeo++ `-res` pore diameters (Angstrom).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ZeoPoreGeometry {
    /// Largest included sphere diameter `D_i`.
    pub di: f64,
    /// Largest free sphere diameter `D_f`.
    pub df: f64,
    /// Largest included sphere diameter along a free path `D_if`.
    pub dif: f64,
}

/// Computes `D_i`, `D_f` and `D_if` from a periodic radical Voronoi network.
///
/// `radii` maps each element symbol to its sphere radius. The result follows
/// Zeo++ 0.3 `network -res`: node clearance is the minimum generating-atom
/// distance minus its radius over all cells that produce the vertex, edge
/// clearance is the minimum generating-atom distance to the edge segment minus
/// its radius, and the four generating atoms' radii define the power diagram.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a missing or invalid radius, a structure
/// with fewer than two P1 atoms, or a tessellation that does not close within
/// the maximum cutoff.
pub fn zeo_pore_geometry(
    structure: &Structure,
    radii: &BTreeMap<String, f64>,
) -> Result<ZeoPoreGeometry, Error> {
    let p1 = structure.p1()?;
    if p1.atoms.len() < 2 {
        return Err(Error::InvalidInput(
            "Zeo++ pore geometry needs at least two P1 atoms".to_owned(),
        ));
    }
    let mut atom_radii = Vec::with_capacity(p1.atoms.len());
    for atom in &p1.atoms {
        let radius = radii.get(&atom.element).copied().ok_or_else(|| {
            Error::InvalidInput(format!("no radius supplied for element {:?}", atom.element))
        })?;
        if !radius.is_finite() || radius < 0.0 {
            return Err(Error::InvalidInput(format!(
                "radius for element {:?} must be finite and non-negative, got {radius}",
                atom.element
            )));
        }
        atom_radii.push(radius);
    }
    let (nodes, raw_edges) = build_network(structure, &p1, &atom_radii)?;
    let node_radii: Vec<f64> = nodes.iter().map(|node| node.radius).collect();
    let mut edges = Vec::with_capacity(raw_edges.len());
    for ((from, to, shift), radius) in raw_edges {
        let Some(&from_radius) = node_radii.get(from) else {
            continue;
        };
        let Some(&to_radius) = node_radii.get(to) else {
            continue;
        };
        edges.push(GraphEdge {
            from,
            to,
            shift,
            weight: radius.min(from_radius).min(to_radius),
        });
    }
    edges.sort_by(|left, right| {
        right.weight.total_cmp(&left.weight).then_with(|| {
            (left.from, left.to, left.shift).cmp(&(right.from, right.to, right.shift))
        })
    });
    let di = 2.0 * node_radii.iter().copied().fold(0.0_f64, f64::max);
    let df_radius = maximum_free_radius(&edges, node_radii.len());
    let dif = if df_radius > 0.0 {
        2.0 * included_radius_at(&edges, &node_radii, df_radius)
    } else {
        0.0
    };
    Ok(ZeoPoreGeometry {
        di,
        df: 2.0 * df_radius,
        dif,
    })
}

fn closed_tessellation(
    structure: &Structure,
    p1: &P1Cell,
    radii: &[f64],
) -> Result<xtalforge_core::VoronoiReport, Error> {
    let volume = p1.lattice.volume().abs();
    let matrix = p1.lattice.matrix();
    let longest = matrix.iter().map(|row| norm(*row)).fold(0.0_f64, f64::max);
    let mut cutoff = (0.5 * longest).max(MIN_CUTOFF);
    loop {
        let report = radical_voronoi(structure, cutoff, radii)?;
        if (report.total_volume - volume).abs() <= 1e-6 * volume.max(1.0) {
            return Ok(report);
        }
        cutoff *= 1.2;
        if cutoff > MAX_CUTOFF {
            return Err(Error::InvalidInput(format!(
                "the radical Voronoi cell did not close within {MAX_CUTOFF} Angstrom"
            )));
        }
    }
}

type EdgeMap = BTreeMap<(usize, usize, [i32; 3]), f64>;

#[derive(Debug, Clone, Copy)]
struct NetworkNode {
    frac: [f64; 3],
    radius: f64,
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
    p1.lattice.inverse().map(|row| {
        let length = norm(row);
        if length <= 0.0 {
            1
        } else {
            ((1.0 / (length * tolerance)).floor() as i64).clamp(1, 1_000_000)
        }
    })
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
                    let distance = norm(p1.lattice.to_cart(sub(delta, rounded)));
                    if distance <= MERGE_TOLERANCE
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

fn build_network(
    structure: &Structure,
    p1: &P1Cell,
    atom_radii: &[f64],
) -> Result<(Vec<NetworkNode>, EdgeMap), Error> {
    let report = closed_tessellation(structure, p1, atom_radii)?;
    let quantization = quantization_bins(p1, MERGE_TOLERANCE);
    let mut nodes = Vec::new();
    let mut bins: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let mut edges: EdgeMap = BTreeMap::new();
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
            let clearance = (norm(*vertex) - atom_radius).max(0.0);
            let node =
                find_or_insert_node(&mut nodes, &mut bins, p1, frac, clearance, quantization);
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
            let clearance = (distance_to_segment([0.0; 3], first_occ.local, second_occ.local)
                - atom_radius)
                .max(0.0);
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
                edges
                    .entry((from, to, shift))
                    .and_modify(|radius: &mut f64| *radius = radius.min(clearance))
                    .or_insert(clearance);
            }
        }
    }
    Ok((nodes, edges))
}

#[derive(Debug, Clone, Copy)]
struct GraphEdge {
    from: usize,
    to: usize,
    shift: [i32; 3],
    weight: f64,
}

#[derive(Debug)]
struct PotentialUnion {
    parent: Vec<usize>,
    rank: Vec<u8>,
    potential: Vec<[i32; 3]>,
    percolates: Vec<bool>,
}

impl PotentialUnion {
    fn new(count: usize) -> Self {
        Self {
            parent: (0..count).collect(),
            rank: vec![0; count],
            potential: vec![[0; 3]; count],
            percolates: vec![false; count],
        }
    }

    fn find(&mut self, node: usize) -> (usize, [i32; 3]) {
        let Some(&parent) = self.parent.get(node) else {
            return (node, [0; 3]);
        };
        if parent == node {
            return (node, [0; 3]);
        }
        let (root, above) = self.find(parent);
        let Some(&link) = self.potential.get(node) else {
            return (root, above);
        };
        let total = [above[0] + link[0], above[1] + link[1], above[2] + link[2]];
        if let Some(slot) = self.potential.get_mut(node) {
            *slot = total;
        }
        if let Some(slot) = self.parent.get_mut(node) {
            *slot = root;
        }
        (root, total)
    }

    fn add_edge(&mut self, edge: &GraphEdge) -> bool {
        let (root_from, from_potential) = self.find(edge.from);
        let (root_to, to_potential) = self.find(edge.to);
        let delta = [
            from_potential[0] + edge.shift[0] - to_potential[0],
            from_potential[1] + edge.shift[1] - to_potential[1],
            from_potential[2] + edge.shift[2] - to_potential[2],
        ];
        if root_from == root_to {
            if delta != [0; 3] {
                if let Some(flag) = self.percolates.get_mut(root_from) {
                    *flag = true;
                }
                return true;
            }
            return false;
        }
        let rank_from = self.rank.get(root_from).copied().unwrap_or(0);
        let rank_to = self.rank.get(root_to).copied().unwrap_or(0);
        if rank_from < rank_to {
            if let Some(slot) = self.parent.get_mut(root_from) {
                *slot = root_to;
            }
            if let Some(slot) = self.potential.get_mut(root_from) {
                *slot = [-delta[0], -delta[1], -delta[2]];
            }
            if self.percolates.get(root_from).copied().unwrap_or(false)
                && let Some(slot) = self.percolates.get_mut(root_to)
            {
                *slot = true;
            }
        } else {
            if let Some(slot) = self.parent.get_mut(root_to) {
                *slot = root_from;
            }
            if let Some(slot) = self.potential.get_mut(root_to) {
                *slot = delta;
            }
            if self.percolates.get(root_to).copied().unwrap_or(false)
                && let Some(slot) = self.percolates.get_mut(root_from)
            {
                *slot = true;
            }
            if rank_from == rank_to
                && let Some(slot) = self.rank.get_mut(root_from)
            {
                *slot = rank_from.saturating_add(1);
            }
        }
        false
    }
}

fn maximum_free_radius(edges: &[GraphEdge], node_count: usize) -> f64 {
    let mut components = PotentialUnion::new(node_count);
    for edge in edges {
        if components.add_edge(edge) {
            return edge.weight.max(0.0);
        }
    }
    0.0
}

fn included_radius_at(edges: &[GraphEdge], node_radii: &[f64], threshold: f64) -> f64 {
    let mut components = PotentialUnion::new(node_radii.len());
    for edge in edges {
        if edge.weight + 1e-9 < threshold {
            break;
        }
        let _ = components.add_edge(edge);
    }
    let mut best = 0.0_f64;
    for (index, &radius) in node_radii.iter().enumerate() {
        let (root, _) = components.find(index);
        if components.percolates.get(root).copied().unwrap_or(false) {
            best = best.max(radius);
        }
    }
    best
}
