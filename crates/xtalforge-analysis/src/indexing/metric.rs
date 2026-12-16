//! Shared metric search helpers for powder indexing.

#![allow(clippy::indexing_slicing)] // fixed-size local matrices

use std::collections::BTreeSet;

use crate::peaks::Peak;

use super::fom::{evaluate_cell, index_limit};
use super::{CellMetric, IndexedCell, IndexingOptions, LatticeSystem};

/// `Q = A h^2 + B k^2 + C l^2 + D h l` coefficients and the Miller indices
/// they came from.
pub(super) type Combo = ([f64; 4], [i32; 3]);

/// Coefficients of `Q = A h^2 + B k^2 + C l^2 + D h l` for one family.
pub(super) fn coefficients(system: LatticeSystem, hkl: [i32; 3]) -> [f64; 4] {
    let [h, k, l] = hkl.map(f64::from);
    match system {
        LatticeSystem::Cubic => [h * h + k * k + l * l, 0.0, 0.0, 0.0],
        LatticeSystem::Tetragonal => [h * h + k * k, l * l, 0.0, 0.0],
        LatticeSystem::Hexagonal => [h * h + h * k + k * k, l * l, 0.0, 0.0],
        LatticeSystem::Orthorhombic => [h * h, k * k, l * l, 0.0],
        LatticeSystem::Monoclinic => [h * h, k * k, l * l, h * l],
    }
}

/// Distinct coefficient vectors for a family.
pub(super) fn combinations(system: LatticeSystem, max_index: i32) -> Vec<Combo> {
    let mut seen: BTreeSet<[u64; 4]> = BTreeSet::new();
    let mut out: Vec<Combo> = Vec::new();
    let range: Vec<i32> = (-max_index..=max_index).collect();
    for h in &range {
        for k in 0..=max_index {
            for l in &range {
                if *h == 0 && k == 0 && *l == 0 {
                    continue;
                }
                let (h, k, l) = (*h, k, *l);
                let mut coefficients = coefficients(system, [h, k, l]);
                for value in &mut coefficients {
                    if *value == 0.0 {
                        *value = 0.0;
                    }
                }
                if seen.insert(coefficients.map(f64::to_bits)) {
                    out.push((coefficients, [h, k, l]));
                }
            }
        }
    }
    out.sort_by_key(|(_, hkl)| hkl[0] * hkl[0] + hkl[1] * hkl[1] + hkl[2] * hkl[2]);
    out
}

/// Combo indices grouped by their squared-index cost, cheapest first.
pub(super) fn grouped_combos(combos: &[Combo]) -> Vec<(i32, Vec<usize>)> {
    let mut grouped: Vec<(i32, Vec<usize>)> = Vec::new();
    for (index, (_, hkl)) in combos.iter().enumerate() {
        let cost = hkl.iter().map(|value| value * value).sum::<i32>();
        match grouped.last_mut() {
            Some((value, indices)) if *value == cost => indices.push(index),
            _ => grouped.push((cost, vec![index])),
        }
    }
    grouped
}

/// Index subsets of `0..count` with `size` entries.
pub(super) fn choose(count: usize, size: usize) -> Vec<Vec<usize>> {
    let mut out = Vec::new();
    let mut current = Vec::with_capacity(size);
    choose_into(0, count, size, &mut current, &mut out);
    out
}

fn choose_into(
    start: usize,
    count: usize,
    size: usize,
    current: &mut Vec<usize>,
    out: &mut Vec<Vec<usize>>,
) {
    if current.len() == size {
        out.push(current.clone());
        return;
    }
    for index in start..count {
        current.push(index);
        choose_into(index + 1, count, size, current, out);
        current.pop();
    }
}

/// Solves the first `size` rows of an `n`-unknown linear system.
pub(super) fn solve(matrix: &[[f64; 4]; 4], rhs: &[f64; 4], size: usize) -> Option<[f64; 4]> {
    let mut augmented = [[0.0; 5]; 4];
    for (row, target) in augmented.iter_mut().take(size).enumerate() {
        let source = matrix.get(row)?;
        for (column, cell) in target.iter_mut().take(size).enumerate() {
            *cell = *source.get(column)?;
        }
        target[size] = *rhs.get(row)?;
    }
    for pivot in 0..size {
        let mut best = pivot;
        for row in (pivot + 1)..size {
            if augmented[row][pivot].abs() > augmented[best][pivot].abs() {
                best = row;
            }
        }
        if augmented[best][pivot].abs() < 1e-12 {
            return None;
        }
        augmented.swap(pivot, best);
        let divisor = augmented[pivot][pivot];
        for cell in augmented[pivot].iter_mut().skip(pivot) {
            *cell /= divisor;
        }
        for row in 0..size {
            if row == pivot {
                continue;
            }
            let factor = augmented[row][pivot];
            if factor == 0.0 {
                continue;
            }
            let pivot_row = augmented[pivot];
            for (column, cell) in augmented[row].iter_mut().enumerate().skip(pivot) {
                *cell -= factor * pivot_row[column];
            }
        }
    }
    let mut solution = [0.0; 4];
    for row in 0..size {
        solution[row] = augmented[row][size];
    }
    Some(solution)
}

/// Refines the metric by linear least squares on the matched reflections.
pub(super) fn refine(
    system: LatticeSystem,
    indexed: &[super::IndexedPeak],
    wavelength: f64,
) -> Option<CellMetric> {
    let count = system.parameters();
    let mut normal = [[0.0; 4]; 4];
    let mut rhs = [0.0; 4];
    for peak in indexed {
        let theta = peak.two_theta.to_radians() / 2.0;
        let q = (2.0 * theta.sin() / wavelength).powi(2);
        let coefficients = coefficients(system, peak.hkl);
        for row in 0..count {
            for column in 0..count {
                normal[row][column] += coefficients[row] * coefficients[column];
            }
            rhs[row] += coefficients[row] * q;
        }
    }
    let solution = solve(&normal, &rhs, count)?;
    system.cell(&solution)
}

/// Evaluates a solved cell, refines it on the matched peaks and records it.
#[allow(clippy::too_many_arguments)] // one candidate carries its search context
pub(super) fn accept_candidate(
    system: LatticeSystem,
    cell: CellMetric,
    peaks: &[Peak],
    wavelength: f64,
    options: &IndexingOptions,
    seen: &mut BTreeSet<[i64; 6]>,
    found: &mut Vec<IndexedCell>,
) -> bool {
    let key = cell.key();
    if !seen.insert(key) {
        return false;
    }
    let Ok(evaluation) = evaluate_cell(&cell, peaks, wavelength, options.tolerance) else {
        return false;
    };
    if evaluation.completeness < options.min_completeness {
        return false;
    }
    found.push(IndexedCell {
        system,
        cell,
        peaks: evaluation.indexed,
        completeness: evaluation.completeness,
        mean_error: evaluation.mean_error,
        m20: evaluation.figures.m20,
        f_n: evaluation.figures.f_n,
        coverage: evaluation.figures.coverage,
    });
    true
}

/// Whether a candidate is clearly the pattern's lattice and later ones need
/// not be explored: almost every line fits tightly and the predicted-line
/// density stays moderate.
pub(super) fn settled(candidate: &IndexedCell, options: &IndexingOptions) -> bool {
    candidate.completeness >= 0.94
        && candidate.mean_error <= 0.2 * options.tolerance
        && candidate.coverage >= 0.16
}

/// Refines one evaluated candidate by least squares on matched reflections.
///
/// The window grows from the unambiguous low-angle lines to the whole
/// pattern, and every pass re-matches the hkl.
pub(super) fn refine_candidate(
    candidate: &IndexedCell,
    peaks: &[Peak],
    wavelength: f64,
    options: &IndexingOptions,
) -> Option<IndexedCell> {
    let mut cell = candidate.cell;
    let Ok(mut evaluation) = evaluate_cell(&cell, peaks, wavelength, options.tolerance) else {
        return None;
    };
    for window in [8_usize, 16, usize::MAX] {
        let take = evaluation.indexed.len().min(window);
        let refined = refine(candidate.system, &evaluation.indexed[..take], wavelength)?;
        if !refined.is_plausible(options.max_volume) {
            break;
        }
        let Ok(refined_evaluation) = evaluate_cell(&refined, peaks, wavelength, options.tolerance)
        else {
            break;
        };
        if refined_evaluation.completeness < evaluation.completeness {
            break;
        }
        cell = refined;
        evaluation = refined_evaluation;
    }
    Some(IndexedCell {
        system: candidate.system,
        cell,
        peaks: evaluation.indexed,
        completeness: evaluation.completeness,
        mean_error: evaluation.mean_error,
        m20: evaluation.figures.m20,
        f_n: evaluation.figures.f_n,
        coverage: evaluation.figures.coverage,
    })
}

/// Number of predicted reflections with `Q <= max_q` in one hemisphere.
pub(super) fn reflection_count(cell: &CellMetric, max_q: f64) -> usize {
    let Some(terms) = cell.reciprocal_terms() else {
        return 0;
    };
    let limit = index_limit(cell, max_q);
    let cutoff = max_q * (1.0 + 1e-9);
    let [t11, t22, t33, t12, t13, t23, scale] = terms;
    let mut count = 0usize;
    for h in 0..=limit {
        let hf = f64::from(h);
        let hh = hf * hf * t11;
        let k_min = if h == 0 { 0 } else { -limit };
        for k in k_min..=limit {
            let kf = f64::from(k);
            let kk = kf * kf * t22;
            let hk = 2.0 * hf * kf * t12;
            let l_min = if h == 0 && k == 0 { 1 } else { -limit };
            for l in l_min..=limit {
                let lf = f64::from(l);
                let q = (hh + kk + lf * lf * t33 + hk + 2.0 * hf * lf * t13 + 2.0 * kf * lf * t23)
                    * scale;
                if q > 0.0 && q.is_finite() && q <= cutoff {
                    count += 1;
                }
            }
        }
    }
    count
}
