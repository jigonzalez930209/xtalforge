//! Metric-family search behind [`super::index_pattern`] (Task 7.5.1).

use std::collections::BTreeSet;

use xtalforge_core::Error;

use crate::peaks::Peak;

use super::fom::peak_q;
use super::{IndexedCell, IndexingOptions, LatticeSystem};

use super::metric::{
    Combo, accept_candidate, choose, combinations, grouped_combos, settled, solve,
};

/// Solves every requested family and returns the raw candidates.
pub(crate) fn index_general(
    peaks: &[Peak],
    wavelength: f64,
    options: &IndexingOptions,
) -> Result<Vec<IndexedCell>, Error> {
    let mut found = Vec::new();
    for system in &options.systems {
        let mut seen = BTreeSet::new();
        if *system == LatticeSystem::Monoclinic {
            let offsets = search_offsets(peaks.len(), *system, options);
            for (start, budget) in offsets {
                let before = found.len();
                let solved = super::monoclinic::solve_monoclinic(
                    peaks,
                    wavelength,
                    &IndexingOptions {
                        max_evaluations: budget,
                        ..options.clone()
                    },
                    start,
                    &mut seen,
                )?;
                found.extend(solved);
                if found.len() > before && found.last().is_some_and(|cell| settled(cell, options)) {
                    break;
                }
            }
            continue;
        }
        let offsets = search_offsets(peaks.len(), *system, options);
        for (start, budget) in offsets {
            let before = found.len();
            let solved = solve_family(
                *system,
                peaks,
                wavelength,
                &IndexingOptions {
                    max_evaluations: budget,
                    ..options.clone()
                },
                start,
                &mut seen,
            )?;
            found.extend(solved);
            if found.len() > before && found.last().is_some_and(|cell| settled(cell, options)) {
                break;
            }
        }
    }
    Ok(found)
}

/// Search windows starting at 0..=4; five shares of the evaluation budget
/// let first-window impurity lines be skipped without losing determinism.
fn search_offsets(
    peak_count: usize,
    system: LatticeSystem,
    options: &IndexingOptions,
) -> Vec<(usize, usize)> {
    let parameters = system.parameters();
    if peak_count < parameters {
        return Vec::new();
    }
    let max_start = (peak_count - parameters).min(4);
    let count = max_start + 1;
    let per = (options.max_evaluations / count).max(1);
    (0..=max_start).map(|start| (start, per)).collect()
}

fn solve_family(
    system: LatticeSystem,
    peaks: &[Peak],
    wavelength: f64,
    options: &IndexingOptions,
    start: usize,
    seen: &mut BTreeSet<[i64; 6]>,
) -> Result<Vec<IndexedCell>, Error> {
    let parameters = system.parameters();
    if peaks.len() < parameters {
        return Ok(Vec::new());
    }
    let combos = combinations(system, effective_index(system, options.max_index));
    if combos.is_empty() {
        return Ok(Vec::new());
    }
    // The first lines of a family are often degenerate for the solve (a
    // tetragonal pattern starts with h00 and hk0, both with l = 0), so a few
    // extra lines are offered and the singular subsets are skipped.
    let window = match system {
        LatticeSystem::Cubic => 3.min(peaks.len().saturating_sub(start)),
        LatticeSystem::Orthorhombic => 4.min(peaks.len().saturating_sub(start)),
        LatticeSystem::Monoclinic => 6.min(peaks.len().saturating_sub(start)),
        _ => 4.min(peaks.len().saturating_sub(start)),
    };
    if window < parameters {
        return Ok(Vec::new());
    }
    let mut subsets: Vec<Vec<usize>> = choose(window, parameters)
        .into_iter()
        .map(|subset| subset.into_iter().map(|index| index + start).collect())
        .collect();
    if parameters >= 2 {
        let maximum = peaks
            .iter()
            .map(|peak| peak.intensity)
            .fold(0.0_f64, f64::max)
            .max(0.0);
        let weak_cut = maximum * 1e-3;
        subsets.sort_by(|first, second| {
            let rank = |subset: &[usize]| {
                let weak = subset
                    .iter()
                    .filter_map(|index| peaks.get(*index))
                    .filter(|peak| peak.intensity < weak_cut)
                    .count();
                let sum: usize = subset.iter().sum();
                (weak, sum)
            };
            rank(first).cmp(&rank(second))
        });
    }
    let mut found = Vec::new();
    let mut assignment = vec![0usize; parameters];
    let grouped = grouped_combos(&combos);
    let Some(&(min_cost, _)) = grouped.first() else {
        return Ok(found);
    };
    let Some(&(max_cost, _)) = grouped.last() else {
        return Ok(found);
    };
    let mut remaining_budget = options.max_evaluations;
    let subset_cap = options.max_evaluations.max(1);
    for subset in &subsets {
        if remaining_budget == 0 {
            break;
        }
        let mut budget = remaining_budget.min(subset_cap);
        for total in (parameters as i32 * min_cost)..=(parameters as i32 * max_cost) {
            if budget == 0 {
                break;
            }
            assign_combos(
                AssignContext {
                    system,
                    combos: &combos,
                    grouped: &grouped,
                    peaks,
                    wavelength,
                    options,
                    subset,
                    remaining: total,
                },
                0,
                &mut assignment,
                &mut budget,
                seen,
                &mut found,
            );
        }
        let spent = remaining_budget.min(subset_cap) - budget;
        remaining_budget -= spent;
        if found.last().is_some_and(|cell| settled(cell, options)) {
            break;
        }
    }
    Ok(found)
}

fn effective_index(system: LatticeSystem, max_index: i32) -> i32 {
    match system {
        // Four unknowns make the enumeration the expensive part; the wide
        // retry (options.max_index + 1) is the one that reaches index two.
        LatticeSystem::Monoclinic if max_index <= 3 => 1,
        LatticeSystem::Monoclinic => 2,
        _ => max_index,
    }
}

struct AssignContext<'a> {
    system: LatticeSystem,
    combos: &'a [Combo],
    grouped: &'a [(i32, Vec<usize>)],
    peaks: &'a [Peak],
    wavelength: f64,
    options: &'a IndexingOptions,
    subset: &'a [usize],
    remaining: i32,
}

#[allow(clippy::too_many_arguments)] // recursion threads the search state
fn assign_combos(
    context: AssignContext<'_>,
    depth: usize,
    assignment: &mut [usize],
    budget: &mut usize,
    seen: &mut BTreeSet<[i64; 6]>,
    found: &mut Vec<IndexedCell>,
) {
    if *budget == 0 {
        return;
    }
    if depth == assignment.len() {
        if context.remaining == 0 {
            *budget -= 1;
            let before = found.len();
            evaluate_solution(&context, assignment, seen, found);
            if found.len() > before
                && found
                    .last()
                    .is_some_and(|candidate| settled(candidate, context.options))
            {
                *budget = 0;
            }
        }
        return;
    }
    let left = assignment.len() - depth - 1;
    let min_cost = context.grouped.first().map_or(0, |(cost, _)| *cost);
    let max_cost = context.grouped.last().map_or(0, |(cost, _)| *cost);
    let (min_step, max_step) = if left == 0 {
        (0_i32, 0_i32)
    } else {
        (min_cost * left as i32, max_cost * left as i32)
    };
    for (cost, indices) in context.grouped {
        let rest = context.remaining - *cost;
        if rest < min_step {
            break;
        }
        if rest > max_step {
            continue;
        }
        for index in indices {
            if *budget == 0 {
                return;
            }
            if let Some(slot) = assignment.get_mut(depth) {
                *slot = *index;
            }
            assign_combos(
                AssignContext {
                    system: context.system,
                    combos: context.combos,
                    grouped: context.grouped,
                    peaks: context.peaks,
                    wavelength: context.wavelength,
                    options: context.options,
                    subset: context.subset,
                    remaining: rest,
                },
                depth + 1,
                assignment,
                budget,
                seen,
                found,
            );
        }
    }
}

#[allow(clippy::too_many_arguments)] // one candidate carries its search context
fn evaluate_solution(
    context: &AssignContext<'_>,
    assignment: &[usize],
    seen: &mut BTreeSet<[i64; 6]>,
    found: &mut Vec<IndexedCell>,
) {
    let system = context.system;
    let parameters = system.parameters();
    let mut matrix = [[0.0; 4]; 4];
    let mut rhs = [0.0; 4];
    for (row, (combo_index, peak_index)) in assignment.iter().zip(context.subset).enumerate() {
        let Some(combo) = context.combos.get(*combo_index) else {
            return;
        };
        let Some(peak) = context.peaks.get(*peak_index) else {
            return;
        };
        let Ok(q) = peak_q(peak, context.wavelength) else {
            return;
        };
        if let Some(target) = matrix.get_mut(row) {
            *target = combo.0;
        }
        if let Some(slot) = rhs.get_mut(row) {
            *slot = q;
        }
    }
    let Some(solution) = solve(&matrix, &rhs, parameters) else {
        return;
    };
    let Some(cell) = system.cell(&solution) else {
        return;
    };
    if !cell.is_plausible(context.options.max_volume) {
        return;
    }
    accept_candidate(
        system,
        cell,
        context.peaks,
        context.wavelength,
        context.options,
        seen,
        found,
    );
}
