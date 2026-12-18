//! Sub-voxel refinement of the largest included sphere (Task 23.2.4).

use std::collections::BTreeMap;

use xtalforge_analysis::DistanceGrid;
use xtalforge_core::{Error, Structure};

/// Refines the largest included sphere from the best grid samples.
///
/// The grid gives a lower bound; a pattern search on the exact
/// distance-to-nearest-atom-surface then reaches the Voronoi vertex that
/// carries `D_i` without materialising the whole tessellation.
pub(crate) fn refined_lcd(
    structure: &Structure,
    radii: &BTreeMap<String, f64>,
    grid: &DistanceGrid,
) -> Result<f64, Error> {
    let p1 = structure.p1()?;
    let atoms = p1
        .atoms
        .iter()
        .filter_map(|atom| {
            radii
                .get(&atom.element)
                .copied()
                .map(|radius| (atom.frac, radius))
        })
        .collect::<Vec<_>>();
    if atoms.is_empty() {
        return Ok(0.0);
    }
    let [n_x, n_y, n_z] = grid.grid.shape;
    let mut samples = grid
        .grid
        .data
        .iter()
        .copied()
        .enumerate()
        .filter(|(_, value)| value.is_finite() && *value > 0.0)
        .collect::<Vec<_>>();
    samples.sort_by(|left, right| right.1.total_cmp(&left.1));
    let step = grid.spacing().max(0.05);
    let mut best = grid.largest_included_diameter() / 2.0;
    for (flat, _) in samples.into_iter().take(32) {
        let x = flat % n_x;
        let y = (flat / n_x) % n_y;
        let z = flat / (n_x * n_y);
        let frac = [
            x as f64 / n_x as f64,
            y as f64 / n_y as f64,
            z as f64 / n_z as f64,
        ];
        let mut point = p1.lattice.to_cart(frac);
        let mut clearance = exact_clearance(&p1.lattice, &atoms, point);
        let mut size = step;
        while size > 1e-4 {
            let mut improved = false;
            for axis in 0..3 {
                for sign in [-1.0, 1.0] {
                    let mut candidate = point;
                    let Some(slot) = candidate.get_mut(axis) else {
                        continue;
                    };
                    *slot += sign * size;
                    let value = exact_clearance(&p1.lattice, &atoms, candidate);
                    if value > clearance + 1e-9 {
                        point = candidate;
                        clearance = value;
                        improved = true;
                    }
                }
            }
            if !improved {
                size *= 0.5;
            }
        }
        best = best.max(clearance);
    }
    Ok(2.0 * best)
}

fn exact_clearance(
    lattice: &xtalforge_core::Lattice,
    atoms: &[([f64; 3], f64)],
    point: [f64; 3],
) -> f64 {
    let frac = lattice.to_frac(point);
    atoms
        .iter()
        .map(|(atom, radius)| {
            lattice
                .minimum_image([frac[0] - atom[0], frac[1] - atom[1], frac[2] - atom[2]])
                .1
                - radius
        })
        .fold(f64::INFINITY, f64::min)
}
