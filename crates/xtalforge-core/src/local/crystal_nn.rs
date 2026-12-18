//! Pymatgen-compatible CrystalNN shell selection.

use crate::P1Atom;
use crate::elements::element_by_symbol;
use crate::local::coordination::{CoordinationNeighbor, electronegativity, to_neighbor};

/// Preference for pairs with a large electronegativity difference.
const CRYSTAL_NN_X_DIFF_WEIGHT: f64 = 3.0;
/// Largest Pauling electronegativity difference used by pymatgen.
const CRYSTAL_NN_MAX_X_DIFF: f64 = 3.3;
/// Pymatgen's lower distance-cutoff offset from the covalent-radius sum.
const CRYSTAL_NN_DISTANCE_LOW: f64 = 0.5;
/// Pymatgen's upper distance-cutoff offset from the covalent-radius sum.
const CRYSTAL_NN_DISTANCE_HIGH: f64 = 1.0;

pub(crate) fn crystal_nn_exact_shell(
    cell: &crate::local::voronoi::VoronoiCell,
    atoms: &[P1Atom],
    centre: usize,
) -> Vec<CoordinationNeighbor> {
    let centre_atom = atoms.get(centre);
    let centre_x = centre_atom.and_then(|atom| electronegativity(&atom.element));
    let max_solid = cell
        .neighbors
        .iter()
        .map(|neighbor| neighbor.solid_angle)
        .fold(0.0_f64, f64::max);
    let mut weighted: Vec<CoordinationNeighbor> = cell
        .neighbors
        .iter()
        .map(|neighbor| {
            let mut converted = to_neighbor(neighbor);
            let mut weight = if max_solid > 0.0 {
                neighbor.solid_angle / max_solid
            } else {
                0.0
            };
            if neighbor.area > 0.0 {
                weight *= neighbor.solid_angle / neighbor.area;
            }
            if let Some(centre_x) = centre_x
                && let Some(neighbor_x) = atoms
                    .get(neighbor.index)
                    .and_then(|atom| electronegativity(&atom.element))
            {
                weight *= 1.0
                    + CRYSTAL_NN_X_DIFF_WEIGHT
                        * ((centre_x - neighbor_x).abs() / CRYSTAL_NN_MAX_X_DIFF).sqrt();
            }
            converted.weight = weight;
            converted
        })
        .collect();
    weighted.sort_by(|first, second| {
        second
            .weight
            .partial_cmp(&first.weight)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                first
                    .distance
                    .partial_cmp(&second.distance)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| (first.index, first.image).cmp(&(second.index, second.image)))
    });
    let highest = weighted.first().map_or(0.0, |neighbor| neighbor.weight);
    if highest <= 0.0 {
        return Vec::new();
    }
    for neighbor in &mut weighted {
        neighbor.weight /= highest;
        let r1 = centre_atom.map_or(0.0, |atom| radius(&atom.element));
        let r2 = atoms
            .get(neighbor.index)
            .map_or(0.0, |atom| radius(&atom.element));
        if r1 > 0.0 && r2 > 0.0 {
            let low = r1 + r2 + CRYSTAL_NN_DISTANCE_LOW;
            let high = r1 + r2 + CRYSTAL_NN_DISTANCE_HIGH;
            let distance = neighbor.distance;
            let distance_weight = if distance <= low {
                1.0
            } else if distance < high {
                ((distance - low) / (high - low) * std::f64::consts::PI)
                    .cos()
                    .mul_add(0.5, 0.5)
            } else {
                0.0
            };
            neighbor.weight *= distance_weight;
        }
        neighbor.weight = (neighbor.weight * 1000.0).round() / 1000.0;
    }
    weighted.sort_by(|first, second| {
        second
            .weight
            .partial_cmp(&first.weight)
            .unwrap_or(std::cmp::Ordering::Equal)
    });
    let mut bins: Vec<f64> = Vec::new();
    for neighbor in &weighted {
        if neighbor.weight > 0.0 && bins.last().is_none_or(|last| *last != neighbor.weight) {
            bins.push(neighbor.weight);
        }
    }
    bins.push(0.0);
    let mut cn_weights: Vec<(usize, f64)> = Vec::new();
    for (position, value) in bins.iter().enumerate() {
        if *value == 0.0 {
            continue;
        }
        let count = weighted
            .iter()
            .filter(|neighbor| neighbor.weight >= *value)
            .count();
        cn_weights.push((count, semicircle_integral(&bins, position)));
    }
    let used: f64 = cn_weights.iter().map(|(_, score)| score).sum();
    let residual = 1.0 - used;
    if residual > 0.0 {
        cn_weights.push((0, residual));
    }
    let Some((best_cn, _)) =
        cn_weights
            .iter()
            .fold(None, |best: Option<(usize, f64)>, (cn, score)| match best {
                Some((_, current)) if *score <= current => best,
                _ => Some((*cn, *score)),
            })
    else {
        return Vec::new();
    };
    if best_cn == 0 {
        return Vec::new();
    }
    weighted
        .into_iter()
        .filter(|neighbor| neighbor.weight > 0.0)
        .take(best_cn)
        .collect()
}

fn radius(symbol: &str) -> f64 {
    element_by_symbol(symbol)
        .map(|element| element.covalent_radius)
        .unwrap_or(0.0)
}

fn semicircle_integral(bins: &[f64], index: usize) -> f64 {
    let radius = 1.0_f64;
    let area = |x: f64| {
        if x >= 1.0 {
            0.25 * std::f64::consts::PI * radius * radius
        } else {
            0.5 * (x * (radius * radius - x * x).sqrt()
                + radius * radius * (x / (radius * radius - x * x).sqrt()).atan())
        }
    };
    let first = bins.get(index).copied().unwrap_or(0.0);
    let second = bins.get(index + 1).copied().unwrap_or(0.0);
    (area(first) - area(second)) / (0.25 * std::f64::consts::PI * radius * radius)
}
