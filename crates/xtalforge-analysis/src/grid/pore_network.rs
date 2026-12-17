//! Radical Voronoi pore geometry matching Zeo++ `-res` (Task 23.2.4).
//!
//! Zeo++ builds a periodic power diagram from atom spheres, merges nearby
//! Voronoi vertices into network nodes and measures each node and edge by the
//! clearance from the generating atom centres. The largest free sphere is the
//! maximum bottleneck of a non-zero lattice cycle in that graph.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use xtalforge_core::{Error, Structure};

use super::pore_channels::{build_network, channel_info};

/// Spheres within this Cartesian distance are one Voronoi network node,
/// matching Zeo++ 0.3 `VOR_NODE_MERGE_THRESHOLD`.
pub(super) const MERGE_TOLERANCE: f64 = 0.02;
/// Smallest search cutoff tried when building the periodic tessellation.
pub(super) const MIN_CUTOFF: f64 = 3.0;
/// Largest search cutoff tried before declaring the cell unbounded.
pub(super) const MAX_CUTOFF: f64 = 128.0;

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
    let network = build_network(structure, &p1, &atom_radii)?;
    let edges_map = network.edges;
    let node_radii: Vec<f64> = network.nodes.iter().map(|node| node.radius).collect();
    let mut edges = Vec::with_capacity(edges_map.len());
    for ((from, to, shift), radius) in edges_map {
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

/// Computes the Zeo++ `-chan` channel dimensionality (0 to 3) from the
/// radical Voronoi network at `probe_radius`.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an invalid or missing radius, a
/// non-finite or negative probe radius, fewer than two P1 atoms, or an
/// unclosed tessellation.
pub fn zeo_channel_dimension(
    structure: &Structure,
    radii: &BTreeMap<String, f64>,
    probe_radius: f64,
) -> Result<usize, Error> {
    if !probe_radius.is_finite() || probe_radius < 0.0 {
        return Err(Error::InvalidInput(format!(
            "probe radius must be non-negative and finite, got {probe_radius}"
        )));
    }
    let p1 = structure.p1()?;
    if p1.atoms.len() < 2 {
        return Err(Error::InvalidInput(
            "Zeo++ channel geometry needs at least two P1 atoms".to_owned(),
        ));
    }
    let atom_radii = atom_radii(&p1, radii)?;
    let network = build_network(structure, &p1, &atom_radii)?;
    Ok(channel_info(&network, probe_radius).channel_dimension)
}

fn atom_radii(
    p1: &xtalforge_core::P1Cell,
    radii: &BTreeMap<String, f64>,
) -> Result<Vec<f64>, Error> {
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
    Ok(atom_radii)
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
