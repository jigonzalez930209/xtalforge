#![allow(clippy::indexing_slicing)] // fixed-size search kernels

//! Site-resolved oxidation states from bond-valence sums (Task 9.3.3, 24.4.3).
//!
//! The estimator follows pymatgen's `BVAnalyzer`: symmetry-equivalent sites
//! form one orbit, each orbit gets a ranked list of candidate states from the
//! ICSD Gaussian and prior, and a depth-first search maximises the posterior
//! product under charge neutrality and a maximum valence difference of one
//! inside an element. A charged structure is reported with its best penalised
//! assignment instead of being rejected.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use xtalforge_core::data::EmbeddedBundle;
use xtalforge_core::{Error, Structure, element_info};
use xtalforge_symmetry::{SymmetryOptions, detect_symmetry};

use crate::bvs::{BvsOptions, bond_valence_sums, p1_structure};

/// The gzip table is decompressed and checksum-verified on first use
/// (Task 15.3.2).
static ICSD_JSON: EmbeddedBundle = EmbeddedBundle::new(
    "xtalforge-analysis/icsd_bv.json.gz",
    include_bytes!("../data/icsd_bv.json.gz"),
    "aab60250ec0e66e05d5a19843d10dc6704eca9802d3f7007667d37055574b5d7",
);

/// Charge below which a cell counts as neutral.
const NEUTRALITY: f64 = 1e-4;
/// Largest difference between two oxidation states of the same element.
const MAX_VALENCE_SPAN: i32 = 1;
/// Combined charge penalty and node cap.
const CHARGE_PENALTY: f64 = 10.0;
const MAX_NODES: usize = 500_000;

/// One ICSD bond-valence distribution.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
struct IcsdData {
    mean: f64,
    std: f64,
}

#[derive(Debug, Clone, Deserialize)]
struct IcsdFile {
    bvsum: BTreeMap<String, IcsdData>,
    occurrence: BTreeMap<String, f64>,
}

/// One estimated oxidation state.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OxidationSite {
    /// P1 atom index.
    pub index: usize,
    /// Element symbol.
    pub element: String,
    /// Estimated oxidation state.
    pub state: i32,
    /// Bond-valence sum used by the estimate.
    pub bvs: f64,
}

/// Oxidation-state estimation result.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct OxidationReport {
    /// Per-atom states.
    pub sites: Vec<OxidationSite>,
    /// Most common state per element.
    pub by_element: BTreeMap<String, i32>,
    /// Site-weighted average state per element.
    pub average_by_element: BTreeMap<String, f64>,
    /// Total charge of the cell.
    pub total_charge: f64,
    /// Negative log posterior of the chosen assignment plus the charge
    /// penalty.
    pub score: f64,
    /// Whether the total charge is neutral within `1e-4`.
    pub neutral: bool,
}

struct Orbit {
    indices: Vec<usize>,
    element: String,
    states: Vec<(i32, f64)>,
}

/// Estimates site-resolved oxidation states from bond-valence sums.
///
/// # Errors
///
/// Returns the errors of [`bond_valence_sums`] or [`Error::InvalidInput`]
/// when an element has no ICSD distribution.
pub fn oxidation_states(
    structure: &Structure,
    options: &BvsOptions,
) -> Result<OxidationReport, Error> {
    let report = bond_valence_sums(structure, options)?;
    let orbits = orbits(structure, &report)?;
    let mut best: Option<(f64, f64, Vec<i32>)> = None;
    let mut current = vec![0_i32; orbits.len()];
    let mut nodes = 0usize;
    search(
        &orbits,
        &mut current,
        0,
        0.0,
        0.0,
        &mut best,
        &mut nodes,
        true,
    );
    if best.is_none() {
        let mut nodes = 0usize;
        search(
            &orbits,
            &mut current,
            0,
            0.0,
            0.0,
            &mut best,
            &mut nodes,
            false,
        );
    }
    let Some((score, charge, states)) = best else {
        return Err(Error::InvalidInput(
            "no oxidation-state combination was found".to_owned(),
        ));
    };
    let mut sites = Vec::with_capacity(report.sites.len());
    let mut counts: BTreeMap<String, BTreeMap<i32, usize>> = BTreeMap::new();
    let mut totals: BTreeMap<String, f64> = BTreeMap::new();
    for (orbit, state) in orbits.iter().zip(&states) {
        for &index in &orbit.indices {
            let Some(site) = report.sites.get(index) else {
                continue;
            };
            sites.push(OxidationSite {
                index,
                element: site.element.clone(),
                state: *state,
                bvs: site.bvs,
            });
            *counts
                .entry(site.element.clone())
                .or_default()
                .entry(*state)
                .or_insert(0) += 1;
            *totals.entry(site.element.clone()).or_insert(0.0) += f64::from(*state);
        }
    }
    sites.sort_by_key(|site| site.index);
    let mut by_element = BTreeMap::new();
    let mut average_by_element = BTreeMap::new();
    for (element, values) in &counts {
        let mut ranked: Vec<(i32, usize)> = values.iter().map(|(s, n)| (*s, *n)).collect();
        ranked.sort_by(|first, second| second.1.cmp(&first.1).then_with(|| first.0.cmp(&second.0)));
        if let Some((state, _)) = ranked.first() {
            by_element.insert(element.clone(), *state);
        }
        let count: usize = values.values().sum();
        let average = totals.get(element).copied().unwrap_or(0.0) / count as f64;
        average_by_element.insert(element.clone(), average);
    }
    Ok(OxidationReport {
        sites,
        by_element,
        average_by_element,
        total_charge: charge,
        score,
        neutral: charge.abs() < NEUTRALITY,
    })
}

fn orbits(
    structure: &Structure,
    report: &crate::bvs::BondValenceReport,
) -> Result<Vec<Orbit>, Error> {
    let p1 = structure.p1()?;
    let snapshot = p1_structure(&p1)?;
    let dataset = detect_symmetry(
        &snapshot,
        SymmetryOptions {
            symprec: 0.1,
            ..SymmetryOptions::default()
        },
    )
    .ok();
    let mut seen = vec![false; report.sites.len()];
    let mut groups: Vec<Vec<usize>> = Vec::new();
    for index in 0..report.sites.len() {
        if seen[index] {
            continue;
        }
        let indices = dataset
            .as_ref()
            .map(|dataset| dataset.equivalents(index))
            .filter(|indices| indices.len() > 1)
            .unwrap_or_else(|| vec![index]);
        for &member in &indices {
            if let Some(flag) = seen.get_mut(member) {
                *flag = true;
            }
        }
        groups.push(indices);
    }
    groups.sort_by(|first, second| {
        let first = first.first().and_then(|index| report.sites.get(*index));
        let second = second.first().and_then(|index| report.sites.get(*index));
        let electronegativity = |site: Option<&crate::bvs::BondValenceSite>| {
            site.and_then(|site| element_info(&site.element).ok())
                .and_then(|element| element.electronegativity)
                .unwrap_or(0.0)
        };
        electronegativity(second)
            .partial_cmp(&electronegativity(first))
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                let first = first.map(|site| site.element.as_str()).unwrap_or("");
                let second = second.map(|site| site.element.as_str()).unwrap_or("");
                first.cmp(second)
            })
    });
    let data = icsd()?;
    let mut orbits = Vec::with_capacity(groups.len());
    for indices in groups {
        let Some(first) = indices.first().and_then(|index| report.sites.get(*index)) else {
            continue;
        };
        let mean = indices
            .iter()
            .filter_map(|index| report.sites.get(*index))
            .map(|site| site.bvs)
            .sum::<f64>()
            / indices.len().max(1) as f64;
        let mut states = Vec::new();
        let mut maximum = 0.0_f64;
        for (key, distribution) in &data.bvsum {
            let Some((symbol, state)) = parse_species(key) else {
                continue;
            };
            if symbol != first.element || state == 0 || distribution.std <= 0.0 {
                continue;
            }
            let prior = data.occurrence.get(key).copied().unwrap_or(0.0);
            if prior <= 0.0 {
                continue;
            }
            let probability = (-((mean - distribution.mean).powi(2))
                / (2.0 * distribution.std * distribution.std))
                .exp()
                / distribution.std
                * prior;
            maximum = maximum.max(probability);
            states.push((state, probability));
        }
        if states.is_empty() {
            return Err(Error::InvalidInput(format!(
                "no oxidation-state distribution for {}",
                first.element
            )));
        }
        states.retain(|(_, probability)| *probability > 0.01 * maximum);
        states.sort_by(|first, second| {
            second
                .1
                .partial_cmp(&first.1)
                .unwrap_or(std::cmp::Ordering::Equal)
                .then_with(|| first.0.cmp(&second.0))
        });
        states.truncate(5);
        orbits.push(Orbit {
            indices,
            element: first.element.clone(),
            states: states
                .into_iter()
                .map(|(state, probability)| (state, -probability.max(1e-300).ln()))
                .collect(),
        });
    }
    Ok(orbits)
}

fn search(
    orbits: &[Orbit],
    current: &mut [i32],
    position: usize,
    charge: f64,
    score: f64,
    best: &mut Option<(f64, f64, Vec<i32>)>,
    nodes: &mut usize,
    require_neutral: bool,
) {
    *nodes += 1;
    if *nodes > MAX_NODES || position > orbits.len() {
        return;
    }
    if position == orbits.len() {
        if !valid_span(orbits, current) {
            return;
        }
        let total = score + CHARGE_PENALTY * charge.abs();
        let better = best
            .as_ref()
            .is_none_or(|(current_score, _, _)| total < *current_score);
        if better {
            *best = Some((total, charge, current.to_vec()));
        }
        return;
    }
    let Some(orbit) = orbits.get(position) else {
        return;
    };
    let (remaining_min, remaining_max) = remaining(orbits, position + 1);
    for &(state, state_score) in &orbit.states {
        let next = charge + f64::from(state) * orbit.indices.len() as f64;
        let minimum = next + remaining_min;
        let maximum = next + remaining_max;
        if require_neutral && (maximum < -NEUTRALITY || minimum > NEUTRALITY) {
            continue;
        }
        current[position] = state;
        search(
            orbits,
            current,
            position + 1,
            next,
            score + state_score,
            best,
            nodes,
            require_neutral,
        );
    }
}

fn remaining(orbits: &[Orbit], position: usize) -> (f64, f64) {
    let mut minimum = 0.0;
    let mut maximum = 0.0;
    for orbit in orbits.iter().skip(position) {
        let count = orbit.indices.len() as f64;
        let low = orbit
            .states
            .iter()
            .map(|(state, _)| *state)
            .min()
            .unwrap_or(0);
        let high = orbit
            .states
            .iter()
            .map(|(state, _)| *state)
            .max()
            .unwrap_or(0);
        minimum += f64::from(low) * count;
        maximum += f64::from(high) * count;
    }
    (minimum, maximum)
}

fn valid_span(orbits: &[Orbit], current: &[i32]) -> bool {
    let mut spans: BTreeMap<&str, (i32, i32)> = BTreeMap::new();
    for (orbit, state) in orbits.iter().zip(current) {
        let entry = spans
            .entry(orbit.element.as_str())
            .or_insert((*state, *state));
        entry.0 = entry.0.min(*state);
        entry.1 = entry.1.max(*state);
    }
    spans
        .values()
        .all(|(minimum, maximum)| maximum - minimum <= MAX_VALENCE_SPAN)
}

fn parse_species(key: &str) -> Option<(String, i32)> {
    let mut letters = String::new();
    let mut rest = key;
    for (index, character) in key.char_indices() {
        if character.is_ascii_alphabetic() && rest == key {
            letters.push(character);
        } else {
            rest = key.get(index..).unwrap_or("");
            break;
        }
    }
    if letters.is_empty() {
        return None;
    }
    let sign = if rest.contains('-') { -1 } else { 1 };
    let digits: String = rest
        .chars()
        .filter(|character| character.is_ascii_digit())
        .collect();
    let magnitude = if digits.is_empty() {
        1
    } else {
        digits.parse::<i32>().ok()?
    };
    Some((letters, sign * magnitude))
}

fn icsd() -> Result<&'static IcsdFile, Error> {
    static DATA: OnceLock<Result<IcsdFile, Error>> = OnceLock::new();
    let cached = DATA.get_or_init(|| {
        let payload = ICSD_JSON.bytes()?;
        serde_json::from_slice(payload)
            .map_err(|error| Error::InvalidInput(format!("invalid ICSD data: {error}")))
    });
    match cached {
        Ok(data) => Ok(data),
        Err(error) => Err(error.clone()),
    }
}
