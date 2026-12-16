//! Monoclinic metric search: solve the zero-cross-term block first.
//!
//! A monoclinic metric is `Q = h^2 A + k^2 B + l^2 C + h l D`. Reflections
//! with `h = 0` or `l = 0` have no `D` term, just like an orthorhombic cell,
//! and determine `A, B, C`; one remaining reflection then determines `D`.

use std::collections::BTreeSet;

use xtalforge_core::Error;

use crate::peaks::Peak;

use super::fom::peak_q;
use super::metric::{
    Combo, accept_candidate, choose, combinations, grouped_combos, reflection_count, settled, solve,
};
use super::{CellMetric, IndexedCell, IndexingOptions, LatticeSystem};

struct ZeroContext<'a> {
    zero: &'a [Combo],
    grouped: &'a [(i32, Vec<usize>)],
    all_combos: &'a [Combo],
    q_windows: &'a [(f64, f64)],
    peaks: &'a [Peak],
    wavelength: f64,
    options: &'a IndexingOptions,
    remaining: i32,
    start: usize,
    window: usize,
    max_q: f64,
}

/// Solves the monoclinic family through its zero-cross-term reflections.
pub(crate) fn solve_monoclinic(
    peaks: &[Peak],
    wavelength: f64,
    options: &IndexingOptions,
    start: usize,
    seen: &mut BTreeSet<[i64; 6]>,
) -> Result<Vec<IndexedCell>, Error> {
    if peaks.len() < 4 {
        return Ok(Vec::new());
    }
    let max_index = options.max_index.min(3);
    let combos = combinations(LatticeSystem::Monoclinic, max_index);
    let zero: Vec<Combo> = combos
        .iter()
        .filter(|(coefficients, _)| coefficients[3] == 0.0)
        .cloned()
        .collect();
    if zero.is_empty() {
        return Ok(Vec::new());
    }
    let grouped = grouped_combos(&zero);
    let Some(&(min_cost, _)) = grouped.first() else {
        return Ok(Vec::new());
    };
    let Some(&(max_cost, _)) = grouped.last() else {
        return Ok(Vec::new());
    };
    let window = 6.min(peaks.len().saturating_sub(start));
    if window < 4 {
        return Ok(Vec::new());
    }
    let mut subsets: Vec<Vec<usize>> = choose(window, 3)
        .into_iter()
        .map(|subset| subset.into_iter().map(|index| index + start).collect())
        .collect();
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
    let Some(start_peaks) = peaks.get(start..) else {
        return Ok(Vec::new());
    };
    let q_windows = q_windows(start_peaks, wavelength, options.tolerance);
    let max_q = peaks
        .iter()
        .filter_map(|peak| peak_q(peak, wavelength).ok())
        .fold(0.0_f64, f64::max);
    let mut found = Vec::new();
    let mut assignment = [0usize; 3];
    let mut remaining_budget = options.max_evaluations;
    let subset_cap = (options.max_evaluations / 2).max(1);
    for subset in &subsets {
        if remaining_budget == 0 {
            break;
        }
        let start_budget = remaining_budget.min(subset_cap);
        let mut budget = start_budget;
        for total in (3 * min_cost)..=(3 * max_cost) {
            if budget == 0 {
                break;
            }
            assign_zero(
                &ZeroContext {
                    zero: &zero,
                    grouped: &grouped,
                    all_combos: &combos,
                    q_windows: &q_windows,
                    peaks,
                    wavelength,
                    options,
                    remaining: total,
                    start,
                    window,
                    max_q,
                },
                subset,
                0,
                &mut assignment,
                &mut budget,
                seen,
                &mut found,
            );
        }
        remaining_budget -= start_budget - budget;
        if found.last().is_some_and(|cell| settled(cell, options)) {
            break;
        }
    }
    Ok(found)
}

#[allow(clippy::too_many_arguments)] // recursion threads the search state
fn assign_zero(
    context: &ZeroContext<'_>,
    subset: &[usize],
    depth: usize,
    assignment: &mut [usize; 3],
    budget: &mut usize,
    seen: &mut BTreeSet<[i64; 6]>,
    found: &mut Vec<IndexedCell>,
) {
    if *budget == 0 {
        return;
    }
    if depth == 3 {
        if context.remaining == 0 {
            *budget -= 1;
            solve_three(context, subset, assignment, budget, seen, found);
        }
        return;
    }
    let left = 2 - depth;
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
            assign_zero(
                &ZeroContext {
                    zero: context.zero,
                    grouped: context.grouped,
                    all_combos: context.all_combos,
                    q_windows: context.q_windows,
                    peaks: context.peaks,
                    wavelength: context.wavelength,
                    options: context.options,
                    remaining: rest,
                    start: context.start,
                    window: context.window,
                    max_q: context.max_q,
                },
                subset,
                depth + 1,
                assignment,
                budget,
                seen,
                found,
            );
        }
    }
}

fn solve_three(
    context: &ZeroContext<'_>,
    subset: &[usize],
    assignment: &[usize; 3],
    budget: &mut usize,
    seen: &mut BTreeSet<[i64; 6]>,
    found: &mut Vec<IndexedCell>,
) {
    let mut matrix = [[0.0; 4]; 4];
    let mut rhs = [0.0; 4];
    for row in 0..3 {
        let Some(combo_index) = assignment.get(row).copied() else {
            return;
        };
        let Some(combo) = context.zero.get(combo_index) else {
            return;
        };
        let Some(peak_index) = subset.get(row).copied() else {
            return;
        };
        let Some(peak) = context.peaks.get(peak_index) else {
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
    let Some(solution) = solve(&matrix, &rhs, 3) else {
        return;
    };
    let [a, b, c, _] = solution;
    if !monoclinic_block_plausible(a, b, c, context.options.max_volume) {
        return;
    }
    let spread_root = (a * c).sqrt();
    for &(q_low, q_high) in context.q_windows {
        let mut possible = false;
        for (coefficients, _) in context.all_combos {
            let base = coefficients[0] * a + coefficients[1] * b + coefficients[2] * c;
            let cross = coefficients[3];
            if cross == 0.0 {
                if base >= q_low && base <= q_high {
                    possible = true;
                    break;
                }
            } else {
                let spread = 2.0 * spread_root * cross.abs();
                if base + spread >= q_low && base - spread <= q_high {
                    possible = true;
                    break;
                }
            }
        }
        if !possible {
            return;
        }
    }
    let mut probes: Vec<usize> = (context.start
        ..(context.start + context.window).min(context.peaks.len()))
        .filter(|index| !subset.contains(index))
        .collect();
    probes.sort_by(|first, second| {
        let first_intensity = context.peaks.get(*first).map_or(0.0, |peak| peak.intensity);
        let second_intensity = context
            .peaks
            .get(*second)
            .map_or(0.0, |peak| peak.intensity);
        second_intensity
            .total_cmp(&first_intensity)
            .then_with(|| first.cmp(second))
    });
    let mut shortlist: Vec<(usize, u64, CellMetric)> = Vec::new();
    for probe in probes {
        let Some(peak) = context.peaks.get(probe) else {
            continue;
        };
        let Ok(q) = peak_q(peak, context.wavelength) else {
            continue;
        };
        for (coefficients, _) in context.all_combos {
            let cross = coefficients[3];
            if cross == 0.0 {
                continue;
            }
            let base = coefficients[0] * a + coefficients[1] * b + coefficients[2] * c;
            let d = (q - base) / cross;
            if !d.is_finite() || a * c - 0.25 * d * d <= 1e-12 {
                continue;
            }
            let Some(cell) = LatticeSystem::Monoclinic.cell(&[a, b, c, d]) else {
                continue;
            };
            if !cell.is_plausible(context.options.max_volume) {
                continue;
            }
            if !matches_windows(a, b, c, d, context.all_combos, context.q_windows) {
                continue;
            }
            let count = reflection_count(&cell, context.max_q);
            let volume_key = cell.volume().to_bits();
            shortlist.push((count, volume_key, cell));
        }
    }
    shortlist.sort_by(|first, second| first.0.cmp(&second.0).then_with(|| first.1.cmp(&second.1)));
    shortlist.dedup_by_key(|entry| entry.2.key());
    for (_, _, cell) in shortlist.into_iter().take(8) {
        let accepted = accept_candidate(
            LatticeSystem::Monoclinic,
            cell,
            context.peaks,
            context.wavelength,
            context.options,
            seen,
            found,
        );
        if accepted
            && found
                .last()
                .is_some_and(|candidate| settled(candidate, context.options))
        {
            *budget = 0;
            return;
        }
    }
}

fn matches_windows(
    a: f64,
    b: f64,
    c: f64,
    d: f64,
    combos: &[Combo],
    windows: &[(f64, f64)],
) -> bool {
    let allowed_misses = windows.len().saturating_sub(6).max(2);
    let max_total = 9usize;
    let mut misses = 0usize;
    let mut total = 0usize;
    for &(q_low, q_high) in windows {
        let mut hits = 0usize;
        for (coefficients, _) in combos {
            let q = coefficients[0] * a
                + coefficients[1] * b
                + coefficients[2] * c
                + coefficients[3] * d;
            if q >= q_low && q <= q_high {
                hits += 1;
            }
        }
        total += hits;
        if total > max_total {
            return false;
        }
        if hits == 0 {
            misses += 1;
            if misses > allowed_misses {
                return false;
            }
        }
    }
    true
}

fn monoclinic_block_plausible(a: f64, b: f64, c: f64, max_volume: f64) -> bool {
    let min_metric = 1.0 / 3600.0;
    if !a.is_finite()
        || !b.is_finite()
        || !c.is_finite()
        || !(min_metric..=1.0).contains(&a)
        || !(min_metric..=0.25).contains(&b)
        || !(min_metric..=1.0).contains(&c)
    {
        return false;
    }
    let volume_min = 1.0 / (a * b * c).sqrt();
    volume_min <= max_volume && 2.0 * volume_min >= 10.0
}

fn q_windows(peaks: &[Peak], wavelength: f64, tolerance: f64) -> Vec<(f64, f64)> {
    peaks
        .iter()
        .take(8)
        .filter_map(|peak| {
            let lower = (peak.two_theta - tolerance).max(1e-9);
            let upper = (peak.two_theta + tolerance).min(179.99);
            let q_low = peak_q(
                &Peak {
                    two_theta: lower,
                    intensity: 1.0,
                    fwhm: 0.1,
                },
                wavelength,
            )
            .ok()?;
            let q_high = peak_q(
                &Peak {
                    two_theta: upper,
                    intensity: 1.0,
                    fwhm: 0.1,
                },
                wavelength,
            )
            .ok()?;
            Some((q_low, q_high))
        })
        .collect()
}
