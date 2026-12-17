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
use super::pore_directions::{GraphEdge, free_diameters};
use super::pore_high_accuracy::expand;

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
    let network = network_for(structure, &p1, &atom_radii)?;
    let edges_map = network.edges;
    let node_radii: Vec<f64> = network.nodes.iter().map(|node| node.radius).collect();
    let mut edges = Vec::with_capacity(edges_map.len());
    for ((from, to, shift), radius) in edges_map.iter() {
        let (from, to, shift, radius) = (*from, *to, *shift, *radius);
        if node_radii.get(from).is_none() || node_radii.get(to).is_none() {
            continue;
        }
        edges.push(GraphEdge {
            from,
            to,
            shift,
            weight: radius.max(0.0),
        });
    }
    let di = 2.0 * node_radii.iter().copied().fold(0.0_f64, f64::max);
    let (df, dif) = free_diameters(&edges, &node_radii);
    Ok(ZeoPoreGeometry { di, df, dif })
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
    let network = network_for(structure, &p1, &atom_radii)?;
    Ok(channel_info(&network, probe_radius).channel_dimension)
}

fn network_for(
    structure: &Structure,
    p1: &xtalforge_core::P1Cell,
    atom_radii: &[f64],
) -> Result<super::pore_channels::BuiltNetwork, Error> {
    if let Some(expanded) = expand(p1, atom_radii)? {
        build_network(&expanded.structure, &expanded.p1, &expanded.radii)
    } else {
        build_network(structure, p1, atom_radii)
    }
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


