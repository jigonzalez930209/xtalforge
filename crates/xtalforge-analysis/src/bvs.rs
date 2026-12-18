#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed-size numeric kernels

//! Bond-valence sums (Task 9.3.3).
//!
//! Parameters follow O'Keefe and Brese, *JACS* 113 (1991) 3226. The site
//! resolved oxidation-state estimator lives in [`crate::oxidation`].

use std::collections::BTreeMap;
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use xtalforge_core::{Error, Structure, neighbors};

const PARAMS_JSON: &str = include_str!("../data/bvparam_1991.json");
const ELECTRONEGATIVE: [&str; 16] = [
    "H", "B", "C", "Si", "N", "P", "As", "Sb", "O", "S", "Se", "Te", "F", "Cl", "Br", "I",
];

/// One bond-valence parameter pair.
#[derive(Debug, Clone, Copy, PartialEq, Deserialize)]
struct BvParameter {
    c: f64,
    r: f64,
}

/// Options for the bond-valence analysis.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct BvsOptions {
    /// Neighbor cutoff in Angstrom.
    pub cutoff: f64,
    /// Distance scale factor applied before the exponential.
    pub scale: f64,
}

impl Default for BvsOptions {
    fn default() -> Self {
        Self {
            cutoff: 5.0,
            scale: 1.0,
        }
    }
}

/// One atom of a bond-valence report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BondValenceSite {
    /// P1 atom index.
    pub index: usize,
    /// Element symbol.
    pub element: String,
    /// Signed bond-valence sum.
    pub bvs: f64,
    /// Number of bonds that contributed.
    pub bonds: usize,
}

/// Bond-valence sums for every atom.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BondValenceReport {
    /// Per-atom sums.
    pub sites: Vec<BondValenceSite>,
}

/// Computes bond-valence sums for every P1 atom.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an invalid cutoff or scale, or the
/// errors of the P1 expansion and neighbor search.
pub fn bond_valence_sums(
    structure: &Structure,
    options: &BvsOptions,
) -> Result<BondValenceReport, Error> {
    if !options.cutoff.is_finite() || options.cutoff <= 0.0 {
        return Err(Error::InvalidInput(
            "bond-valence cutoff must be positive and finite".to_owned(),
        ));
    }
    if !options.scale.is_finite() || options.scale <= 0.0 {
        return Err(Error::InvalidInput(
            "bond-valence distance scale must be positive and finite".to_owned(),
        ));
    }
    let parameters = parameters()?;
    let p1 = structure.p1()?;
    let snapshot = p1_structure(&p1)?;
    let pairs = neighbors(&snapshot, options.cutoff)?;
    let mut sites: Vec<BondValenceSite> = p1
        .atoms
        .iter()
        .enumerate()
        .map(|(index, atom)| BondValenceSite {
            index,
            element: atom.element.clone(),
            bvs: 0.0,
            bonds: 0,
        })
        .collect();
    for pair in pairs {
        let (Some(first), Some(second)) = (p1.atoms.get(pair.i), p1.atoms.get(pair.j)) else {
            continue;
        };
        let Some(value) = pair_valence(
            &first.element,
            &second.element,
            pair.distance * options.scale,
            parameters,
        ) else {
            continue;
        };
        if let Some(entry) = sites.get_mut(pair.i) {
            entry.bvs += value;
            entry.bonds += 1;
        }
        if let Some(entry) = sites.get_mut(pair.j) {
            entry.bvs -= value;
            entry.bonds += 1;
        }
    }
    Ok(BondValenceReport { sites })
}

fn pair_valence(
    first: &str,
    second: &str,
    distance: f64,
    parameters: &BTreeMap<String, BvParameter>,
) -> Option<f64> {
    if first == second {
        return None;
    }
    let first_electronegative = ELECTRONEGATIVE.contains(&first);
    let second_electronegative = ELECTRONEGATIVE.contains(&second);
    if !first_electronegative && !second_electronegative {
        return None;
    }
    let first_parameter = parameters.get(first)?;
    let second_parameter = parameters.get(second)?;
    let c1 = first_parameter.c;
    let c2 = second_parameter.c;
    let r1 = first_parameter.r;
    let r2 = second_parameter.r;
    let denominator = c1 * r1 + c2 * r2;
    if denominator <= 0.0 {
        return None;
    }
    let r0 = r1 + r2 - r1 * r2 * (c1.sqrt() - c2.sqrt()).powi(2) / denominator;
    let magnitude = ((r0 - distance) / 0.31).exp();
    let first_x = xtalforge_core::element_info(first)
        .ok()
        .and_then(|element| element.electronegativity)
        .unwrap_or(0.0);
    let second_x = xtalforge_core::element_info(second)
        .ok()
        .and_then(|element| element.electronegativity)
        .unwrap_or(0.0);
    let sign = if first_x < second_x { 1.0 } else { -1.0 };
    Some(magnitude * sign)
}

fn parameters() -> Result<&'static BTreeMap<String, BvParameter>, Error> {
    static PARAMS: OnceLock<Result<BTreeMap<String, BvParameter>, Error>> = OnceLock::new();
    let cached = PARAMS.get_or_init(|| {
        serde_json::from_str(PARAMS_JSON)
            .map_err(|error| Error::InvalidInput(format!("invalid bond-valence data: {error}")))
    });
    match cached {
        Ok(parameters) => Ok(parameters),
        Err(error) => Err(error.clone()),
    }
}

pub(crate) fn p1_structure(p1: &xtalforge_core::P1Cell) -> Result<Structure, Error> {
    let mut builder = xtalforge_core::StructureBuilder::new("p1", p1.lattice);
    for atom in &p1.atoms {
        builder = builder.site(
            xtalforge_core::Site::new(atom.label.clone(), &atom.element, atom.frac)?
                .with_occupancy(atom.occupancy)?,
        );
    }
    builder.build()
}
