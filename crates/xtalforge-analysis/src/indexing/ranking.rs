//! Candidate filtering and ranking for [`super::index_pattern`].

use std::collections::BTreeMap;

use super::{CellMetric, IndexedCell, IndexingOptions, LatticeSystem};

/// Whether `larger` is a diagonal integer supercell of `smaller` with the
/// same metric angles.
fn is_integer_supercell(larger: &CellMetric, smaller: &CellMetric) -> bool {
    let angle_close = |first: f64, second: f64| (first - second).abs() <= 0.1;
    if !angle_close(larger.alpha, smaller.alpha)
        || !angle_close(larger.beta, smaller.beta)
        || !angle_close(larger.gamma, smaller.gamma)
    {
        return false;
    }
    let mut product = 1_i64;
    for (big, small) in [
        (larger.a, smaller.a),
        (larger.b, smaller.b),
        (larger.c, smaller.c),
    ] {
        if small <= 0.0 {
            return false;
        }
        let ratio = big / small;
        let rounded = ratio.round();
        if rounded < 1.0 || (ratio - rounded).abs() > 0.02 * rounded {
            return false;
        }
        product *= rounded as i64;
    }
    product > 1
}

/// A few unindexed lines are an impurity; 95% counts as fully indexed.
fn completeness_bucket(cell: &IndexedCell) -> i64 {
    if cell.completeness >= 0.95 {
        95
    } else {
        (cell.completeness * 100.0).round() as i64
    }
}

/// Mean position error relative to the tolerance, in coarse classes.
///
/// Exact peaks and fitting rounding land in class 0 together, so the
/// symmetry and completeness preferences decide between them; a cell that
/// only matches the lines near the edge of the tolerance cannot outrank a
/// better-fitting cell merely by indexing more impurity or doublet peaks.
fn error_bucket(cell: &IndexedCell, tolerance: f64) -> i64 {
    let ratio = cell.mean_error / tolerance.max(1e-12);
    if ratio <= 0.2 {
        0
    } else if ratio <= 0.4 {
        1
    } else if ratio <= 0.6 {
        2
    } else {
        3
    }
}

/// Error class, completeness class, symmetry, coverage, M20, volume and F_N.
///
/// The error class groups cells whose mean position error is within 20%,
/// 40% or 60% of the tolerance, so a cell that only fits near the edge of
/// the tolerance cannot outrank a much better fit just by matching extra
/// doublet or impurity peaks. A lower-symmetry cell can always add metric
/// parameters until it indexes every observed line, so completeness is
/// capped at 95% to treat a few impurity lines as unindexed. Among cells
/// with the same error and completeness classes the highest-symmetry
/// description wins, as it does in the reference: a cubic cell that indexes
/// the lines is not reported as one of its orthorhombic subgroups. Within
/// one family, coverage separates a cell from its supercells: the true cell
/// predicts few lines and observes most of them, while a multiple cell
/// predicts the same strong lines plus many absences that are not there.
pub(super) fn rank(
    first: &IndexedCell,
    second: &IndexedCell,
    tolerance: f64,
) -> std::cmp::Ordering {
    error_bucket(first, tolerance)
        .cmp(&error_bucket(second, tolerance))
        .then_with(|| completeness_bucket(second).cmp(&completeness_bucket(first)))
        .then_with(|| first.system.cmp(&second.system))
        .then_with(|| second.coverage.total_cmp(&first.coverage))
        .then_with(|| second.m20.total_cmp(&first.m20))
        .then_with(|| first.cell.volume().total_cmp(&second.cell.volume()))
        .then_with(|| second.f_n.total_cmp(&first.f_n))
}

/// Applies the quality filters, removes integer supercells and sorts the
/// remaining candidates.
pub(super) fn filter_and_rank(
    mut found: Vec<IndexedCell>,
    options: &IndexingOptions,
) -> Vec<IndexedCell> {
    // Within one coverage class a cell whose average position error is much
    // larger than the best cell is an overfit description (a low-symmetry
    // supercell can index every line within tolerance without reproducing
    // their positions). Keep a margin of a tenth of the position tolerance so
    // normal rounding and noise do not drop the true lattice.
    let mut best_error: BTreeMap<i64, f64> = BTreeMap::new();
    for cell in &found {
        let bucket = completeness_bucket(cell);
        let entry = best_error.entry(bucket).or_insert(f64::INFINITY);
        *entry = entry.min(cell.mean_error);
    }
    found.retain(|cell| {
        best_error
            .get(&completeness_bucket(cell))
            .is_none_or(|value| cell.mean_error <= value + 0.1 * options.tolerance)
    });
    // A cell that explains less than 2 % of the lines it predicts below Q20
    // is a dense overfit: a sparse false lattice can index a few strong lines
    // closely while predicting hundreds of absent reflections. The true cell
    // on a copper K alpha doublet pattern keeps about a quarter of its
    // predicted lines even when it cannot index the K alpha 2 satellites.
    found.retain(|cell| cell.coverage >= 0.02);
    // A supercell or an overfit lower-symmetry cell can index the same lines
    // with a much worse figure of merit; within one metric family the best
    // cell is the reference, so a cell whose M20 is below one tenth of
    // that best predicts far too many absent reflections. Comparing only
    // candidates in the same family keeps exact matches in another family
    // (whose error floor inflates M20) from discarding the real lattice.
    let mut best_m20: BTreeMap<LatticeSystem, f64> = BTreeMap::new();
    for cell in &found {
        let entry = best_m20.entry(cell.system).or_insert(f64::MIN);
        *entry = entry.max(cell.m20);
    }
    found.retain(|cell| {
        best_m20
            .get(&cell.system)
            .is_none_or(|value| cell.m20 >= 0.1 * value)
    });
    // Drop diagonal integer supercells when a smaller candidate in the same
    // crystal system is present: a supercell indexes the same lines with a
    // slightly better Rwp by adding reflections and would hide the real cell.
    let is_super: Vec<bool> = found
        .iter()
        .map(|candidate| {
            found.iter().any(|other| {
                other.system == candidate.system
                    && other.cell.volume() < candidate.cell.volume() - 1e-6
                    && other.completeness + 1e-9 >= candidate.completeness
                    && other.mean_error <= candidate.mean_error + 1e-9
                    && is_integer_supercell(&candidate.cell, &other.cell)
            })
        })
        .collect();
    let mut found: Vec<IndexedCell> = found
        .into_iter()
        .zip(is_super)
        .filter_map(|(candidate, supercell)| (!supercell).then_some(candidate))
        .collect();
    found.sort_by(|first, second| rank(first, second, options.tolerance));
    found
}
