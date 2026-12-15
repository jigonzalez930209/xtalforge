//! Voronoi candidate clustering and pseudo-symmetry grouping for interstitials.
//!
//! Mirrors the steps of `pymatgen-analysis-defects`
//! `VoronoiInterstitialGenerator`: coalesce periodic Voronoi vertices,
//! reject candidates too close to the framework, average single-linkage
//! clusters and group inserted structures with a normalized site tolerance.

use std::cmp::Ordering;
use std::collections::BTreeMap;

use xtalforge_core::{Lattice, SymOp};

use crate::interstitial_matcher::{fits_mapping, lattice_mappings, row_mul};

/// Removes coincident periodic vertices from different Voronoi cells.
pub(crate) fn coalesce_vertices(
    lattice: &Lattice,
    vertices: &[[f64; 3]],
    tolerance: f64,
) -> Vec<[f64; 3]> {
    let mut unique: Vec<[f64; 3]> = Vec::new();
    for vertex in vertices {
        let frac = Lattice::wrap(*vertex);
        if unique
            .iter()
            .any(|existing| lattice.distance(*existing, frac) < tolerance)
        {
            continue;
        }
        unique.push(frac);
    }
    unique
}

/// Single-linkage clustering with periodic average coordinates.
pub(crate) fn cluster_nodes(
    lattice: &Lattice,
    vertices: &[[f64; 3]],
    tolerance: f64,
) -> Vec<[f64; 3]> {
    let n = vertices.len();
    let mut parent: Vec<usize> = (0..n).collect();
    for i in 0..n {
        let Some(&first) = vertices.get(i) else {
            continue;
        };
        for j in (i + 1)..n {
            let Some(&second) = vertices.get(j) else {
                continue;
            };
            if lattice.distance(first, second) <= tolerance {
                let root_i = find_root(&mut parent, i);
                let root_j = find_root(&mut parent, j);
                if root_i != root_j {
                    let (keep, merge) = if root_i < root_j {
                        (root_i, root_j)
                    } else {
                        (root_j, root_i)
                    };
                    if let Some(slot) = parent.get_mut(merge) {
                        *slot = keep;
                    }
                }
            }
        }
    }
    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for index in 0..n {
        let root = find_root(&mut parent, index);
        groups.entry(root).or_default().push(index);
    }
    let mut clustered = Vec::with_capacity(groups.len());
    for members in groups.values() {
        let Some(&first_index) = members.first() else {
            continue;
        };
        let Some(&first) = vertices.get(first_index) else {
            continue;
        };
        let count = members.len() as f64;
        let mut sum = [0.0_f64; 3];
        for &index in members {
            let Some(&vertex) = vertices.get(index) else {
                continue;
            };
            let delta = [
                vertex[0] - first[0],
                vertex[1] - first[1],
                vertex[2] - first[2],
            ];
            let (image, _) = lattice.minimum_image(delta);
            sum[0] += first[0] + image[0];
            sum[1] += first[1] + image[1];
            sum[2] += first[2] + image[2];
        }
        let average = Lattice::wrap([sum[0] / count, sum[1] / count, sum[2] / count]);
        clustered.push(average.map(|value| {
            if (value - 1.0).abs() <= 1e-15 {
                0.0
            } else {
                value
            }
        }));
    }
    clustered
}

fn find_root(parent: &mut [usize], mut index: usize) -> usize {
    loop {
        let current = parent.get(index).copied().unwrap_or(index);
        if current == index {
            return index;
        }
        let grand = parent.get(current).copied().unwrap_or(current);
        if let Some(slot) = parent.get_mut(index) {
            *slot = grand;
        }
        index = current;
    }
}

/// Groups candidate sites by the pseudo-symmetry of the inserted structures.
///
/// The host and the inserted site are matched with the pymatgen
/// `StructureMatcher` defaults (`ltol = 0.2`, `stol = 0.3`,
/// `angle_tol = 5`), where `stol` is the maximum displacement normalized by
/// `(V / N)^(1/3)`. Exact host symmetry orbits are evaluated once; the final
/// order follows the first occurrence of each label in the deterministic
/// candidate order sorted by distance from the cell centre.
pub(crate) fn pseudo_symmetry_representatives(
    lattice: &Lattice,
    operations: &[SymOp],
    host_elements: &[String],
    host_frac: &[[f64; 3]],
    candidates: &[[f64; 3]],
) -> Vec<[f64; 3]> {
    let mut ordered: Vec<[f64; 3]> = candidates
        .iter()
        .map(|candidate| Lattice::wrap(*candidate))
        .collect();
    ordered.sort_by(compare_candidates);
    if ordered.len() <= 1 {
        return ordered;
    }
    let mappings = lattice_mappings(lattice, 0.2, 5.0);
    if mappings.is_empty() {
        return ordered;
    }
    let wrapped_host: Vec<[f64; 3]> = host_frac.iter().map(|frac| Lattice::wrap(*frac)).collect();
    let mut species: BTreeMap<String, Vec<usize>> = BTreeMap::new();
    for (index, element) in host_elements.iter().enumerate() {
        species.entry(element.clone()).or_default().push(index);
    }
    let groups: Vec<Vec<usize>> = species.into_values().collect();
    let mapped_hosts: Vec<Vec<[f64; 3]>> = mappings
        .iter()
        .map(|inverse| {
            wrapped_host
                .iter()
                .map(|frac| Lattice::wrap(row_mul(*frac, inverse)))
                .collect()
        })
        .collect();
    let mapped_candidates: Vec<Vec<[f64; 3]>> = mappings
        .iter()
        .map(|inverse| {
            ordered
                .iter()
                .map(|frac| Lattice::wrap(row_mul(*frac, inverse)))
                .collect()
        })
        .collect();
    let (orbit_ids, orbit_reps) = symmetry_orbits(lattice, operations, &ordered);
    let orbit_count = orbit_reps.len();
    let mut orbit_fit = vec![vec![false; orbit_count]; orbit_count];
    for first in 0..orbit_count {
        if let Some(slot) = orbit_fit.get_mut(first).and_then(|row| row.get_mut(first)) {
            *slot = true;
        }
        let Some(&first_rep) = orbit_reps.get(first) else {
            continue;
        };
        for second in (first + 1)..orbit_count {
            let Some(&second_rep) = orbit_reps.get(second) else {
                continue;
            };
            let Some(&target) = ordered.get(second_rep) else {
                continue;
            };
            let fits = fits_inserted(
                lattice,
                &wrapped_host,
                &groups,
                &mapped_hosts,
                &mapped_candidates,
                first_rep,
                target,
            );
            if let Some(row) = orbit_fit.get_mut(first)
                && let Some(slot) = row.get_mut(second)
            {
                *slot = fits;
            }
            if let Some(row) = orbit_fit.get_mut(second)
                && let Some(slot) = row.get_mut(first)
            {
                *slot = fits;
            }
        }
    }
    let n = ordered.len();
    let mut labels: Vec<Option<i64>> = vec![None; n];
    let mut label_num = 0_i64;
    for first in 0..n {
        if labels.get(first).copied().flatten().is_some() {
            continue;
        }
        if let Some(slot) = labels.get_mut(first) {
            *slot = Some(label_num);
        }
        let first_orbit = orbit_ids.get(first).copied().unwrap_or(0);
        for second in (first + 1)..n {
            let second_orbit = orbit_ids.get(second).copied().unwrap_or(0);
            let fits = first_orbit == second_orbit
                || orbit_fit
                    .get(first_orbit)
                    .and_then(|row| row.get(second_orbit))
                    .copied()
                    .unwrap_or(false);
            if !fits {
                continue;
            }
            let existing = labels.get(second).copied().flatten();
            if let Some(other) = existing {
                if let Some(slot) = labels.get_mut(first) {
                    *slot = Some(other);
                }
                label_num -= 1;
            } else {
                let current = labels.get(first).copied().flatten().unwrap_or(label_num);
                if let Some(slot) = labels.get_mut(second) {
                    *slot = Some(current);
                }
            }
        }
        label_num += 1;
    }
    let mut seen: Vec<i64> = Vec::new();
    let mut representatives = Vec::new();
    for (index, label) in labels.iter().enumerate() {
        let value = label.unwrap_or(0);
        if seen.contains(&value) {
            continue;
        }
        seen.push(value);
        if let Some(position) = ordered.get(index) {
            representatives.push(*position);
        }
    }
    representatives
}

fn symmetry_orbits(
    lattice: &Lattice,
    operations: &[SymOp],
    candidates: &[[f64; 3]],
) -> (Vec<usize>, Vec<usize>) {
    let mut orbit_ids = vec![0_usize; candidates.len()];
    let mut representatives: Vec<usize> = Vec::new();
    for (index, position) in candidates.iter().enumerate() {
        let mut matched = None;
        for (orbit, &representative_index) in representatives.iter().enumerate() {
            let Some(&representative) = candidates.get(representative_index) else {
                continue;
            };
            let equivalent = operations.iter().any(|operation| {
                lattice.distance(operation.apply(representative), *position) <= 0.01
            });
            if equivalent {
                matched = Some(orbit);
                break;
            }
        }
        if let Some(orbit) = matched {
            if let Some(slot) = orbit_ids.get_mut(index) {
                *slot = orbit;
            }
        } else {
            let orbit = representatives.len();
            representatives.push(index);
            if let Some(slot) = orbit_ids.get_mut(index) {
                *slot = orbit;
            }
        }
    }
    (orbit_ids, representatives)
}

fn compare_candidates(first: &[f64; 3], second: &[f64; 3]) -> Ordering {
    let squared = |value: &[f64; 3]| -> f64 {
        value
            .iter()
            .map(|component| {
                let delta = component - 0.5;
                delta * delta
            })
            .sum()
    };
    squared(first)
        .partial_cmp(&squared(second))
        .unwrap_or(Ordering::Equal)
        .then_with(|| {
            for (left, right) in first.iter().zip(second) {
                let order = left.partial_cmp(right).unwrap_or(Ordering::Equal);
                if order != Ordering::Equal {
                    return order;
                }
            }
            Ordering::Equal
        })
}

fn fits_inserted(
    lattice: &Lattice,
    host_frac: &[[f64; 3]],
    groups: &[Vec<usize>],
    mapped_hosts: &[Vec<[f64; 3]>],
    mapped_candidates: &[Vec<[f64; 3]>],
    first: usize,
    target_inserted: [f64; 3],
) -> bool {
    for (mapped_host, mapped_candidates) in mapped_hosts.iter().zip(mapped_candidates) {
        let Some(&source_inserted) = mapped_candidates.get(first) else {
            continue;
        };
        if fits_mapping(
            lattice,
            host_frac,
            groups,
            mapped_host,
            source_inserted,
            target_inserted,
        ) {
            return true;
        }
    }
    false
}
