//! Zeo++ channel accessibility for Monte-Carlo pore sampling (Task 24.9.1).

use std::collections::BTreeMap;

use xtalforge_core::{Error, P1Cell, Structure};

use super::super::pore_channels::{build_network, channel_info};

pub(super) struct AccessNetwork {
    cell_nodes: Vec<Vec<(usize, [f64; 3])>>,
    node_radii: Vec<f64>,
    node_accessible: Vec<bool>,
    inflated_radius_sq: Vec<f64>,
    channel_dimension: usize,
}

impl AccessNetwork {
    pub(super) fn build(
        structure: &Structure,
        p1: &P1Cell,
        radii: &BTreeMap<String, f64>,
        probe_radius: f64,
    ) -> Result<Self, Error> {
        let mut inflated = Vec::with_capacity(p1.atoms.len());
        let mut inflated_radius_sq = Vec::with_capacity(p1.atoms.len());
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
            let expanded = radius + probe_radius;
            inflated.push(expanded);
            inflated_radius_sq.push(expanded * expanded);
        }
        let network = build_network(structure, p1, &inflated)?;
        let channels = channel_info(&network, 0.0);
        let node_radii = network.nodes.iter().map(|node| node.radius).collect();
        Ok(Self {
            cell_nodes: network.cell_nodes,
            node_radii,
            node_accessible: channels.node_accessible,
            inflated_radius_sq,
            channel_dimension: channels.channel_dimension,
        })
    }

    pub(super) fn channel_dimension(&self) -> usize {
        self.channel_dimension
    }

    pub(super) fn inflated_radius_sq(&self, index: usize) -> f64 {
        self.inflated_radius_sq.get(index).copied().unwrap_or(0.0)
    }

    /// Matches Zeo++ `isPointInsideAtomAndNotAccessible`: tests the owner
    /// Voronoi cell's nodes for a viable ray to the sample point and returns
    /// that node's channel accessibility.
    pub(super) fn accessible(
        &self,
        owner: usize,
        owner_delta_cart: [f64; 3],
        sampling_radius: f64,
    ) -> bool {
        let Some(nodes) = self.cell_nodes.get(owner) else {
            return true;
        };
        let [px, py, pz] = owner_delta_cart;
        for &(node, local) in nodes {
            let [lx, ly, lz] = local;
            let node_distance = (lx * lx + ly * ly + lz * lz).sqrt();
            if node_distance < sampling_radius {
                continue;
            }
            if self.node_radii.get(node).copied().unwrap_or(1.0) < 0.0 {
                continue;
            }
            let dot = px * (px - lx) + py * (py - ly) + pz * (pz - lz);
            if dot <= 0.0 {
                return self.node_accessible.get(node).copied().unwrap_or(true);
            }
        }
        true
    }
}
