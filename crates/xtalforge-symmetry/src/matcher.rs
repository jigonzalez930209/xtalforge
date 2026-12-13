#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed-size numeric kernels

//! Structure matcher and equality classes (Task 9.1).
//!
//! Two structures match when a unimodular lattice mapping, an origin shift and
//! a species-preserving atom permutation bring every site within `stol`. The
//! search works on standardized primitive cells (Task 17.3.3), so a
//! conventional/primitive pair matches directly and does not depend on the
//! input basis. A supercell relationship is accepted when the volume ratio is
//! an integer and `allow_supercell` is set.

use std::collections::BTreeMap;

use serde::{Deserialize, Serialize};
use xtalforge_core::{Error, Lattice, Site, Structure, StructureBuilder};

use crate::matcher_canonical::prepare;
use crate::matcher_lattice::find_integer_mappings;

/// How species are compared.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SpeciesComparator {
    /// Exact element symbols.
    Exact,
    /// Canonical elements (isotopes collapse to their element).
    Element,
    /// Ignore species and compare geometry only.
    Ignore,
}

/// Options for [`match_structures`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MatcherOptions {
    /// Fractional length tolerance for lattice vectors.
    pub ltol: f64,
    /// Site tolerance in Angstrom.
    pub stol: f64,
    /// Angle tolerance in degrees.
    pub angle_tol: f64,
    /// Species comparator.
    pub comparator: SpeciesComparator,
    /// Whether a supercell relationship is accepted.
    pub allow_supercell: bool,
}

impl Default for MatcherOptions {
    fn default() -> Self {
        Self {
            ltol: 0.2,
            stol: 0.3,
            angle_tol: 5.0,
            comparator: SpeciesComparator::Exact,
            allow_supercell: true,
        }
    }
}

/// The result of matching two structures.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct StructureMatch {
    /// Whether the structures match within the tolerances.
    pub matched: bool,
    /// Root mean square displacement in Angstrom.
    pub rms: f64,
    /// Mapping from first atoms to second atoms.
    pub mapping: Vec<Option<usize>>,
    /// Fractional origin shift applied to the second structure.
    pub translation: [f64; 3],
    /// Lattice mapping `new = M * second`.
    pub lattice_mapping: [[i32; 3]; 3],
    /// Supercell matrix applied to the second structure, when any.
    pub supercell: Option<[[i32; 3]; 3]>,
    /// Number of compared atoms.
    pub n_atoms: usize,
}

/// Decides whether two structures are the same up to basis, origin, mapping
/// and tolerance.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for invalid tolerances, or the errors of
/// the primitive-cell reduction.
pub fn match_structures(
    first: &Structure,
    second: &Structure,
    options: &MatcherOptions,
) -> Result<StructureMatch, Error> {
    validate(options)?;
    let first = prepare(first, options)?;
    let mut second = prepare(second, options)?;
    if first.atoms.is_empty() || second.atoms.is_empty() {
        return Err(Error::InvalidInput(
            "the matcher needs at least one atom per structure".to_owned(),
        ));
    }
    if first.atoms.len() < second.atoms.len() && options.allow_supercell {
        let first_structure = p1_structure(&first)?;
        let second_structure = p1_structure(&second)?;
        let swapped = match_structures(&second_structure, &first_structure, options)?;
        if swapped.matched {
            return Ok(StructureMatch {
                matched: true,
                rms: swapped.rms,
                mapping: Vec::new(),
                translation: [0.0; 3],
                lattice_mapping: swapped.lattice_mapping,
                supercell: swapped.supercell,
                n_atoms: first.atoms.len(),
            });
        }
        return Ok(no_match());
    }
    let ratio = first.lattice.volume() / second.lattice.volume();
    let mut supercell = None;
    if first.atoms.len() != second.atoms.len() {
        if !options.allow_supercell {
            return Ok(no_match());
        }
        let count_ratio = first.atoms.len() as f64 / second.atoms.len() as f64;
        if count_ratio < 1.0 || (count_ratio - count_ratio.round()).abs() > 1e-6 {
            return Ok(no_match());
        }
        let factor = count_ratio.round() as u32;
        if factor == 0 || factor > 64 || (ratio - f64::from(factor)).abs() > 0.5 * f64::from(factor)
        {
            return Ok(no_match());
        }
        let mappings =
            find_integer_mappings(&first.lattice, &second.lattice, options, f64::from(factor))?;
        let Some(matrix) = mappings.first() else {
            return Ok(no_match());
        };
        let integer = matrix.map(|row| row.map(|value| value.round() as i32));
        let expanded = expand(&second, integer)?;
        if expanded.atoms.len() != first.atoms.len() {
            return Ok(no_match());
        }
        second = expanded;
        supercell = Some(integer);
    }
    let mappings = find_integer_mappings(&first.lattice, &second.lattice, options, 1.0)?;
    let mut best: Option<BestMatch> = None;
    for matrix in &mappings {
        let integer = matrix.map(|row| row.map(|value| value.round() as i32));
        let mapped = map_cell(&second, &integer)?;
        let Some((translation, mapping, rms)) = match_sites(&first, &mapped, options) else {
            continue;
        };
        if best
            .as_ref()
            .is_none_or(|(current, _, _, _)| rms < *current)
        {
            best = Some((rms, translation, mapping, integer));
        }
    }
    let Some((rms, translation, mapping, integer)) = best else {
        return Ok(no_match());
    };
    Ok(StructureMatch {
        matched: true,
        rms,
        mapping: mapping.into_iter().map(Some).collect(),
        translation,
        lattice_mapping: integer,
        supercell,
        n_atoms: first.atoms.len(),
    })
}

/// Groups structures into deterministic equality classes.
///
/// Classes are ordered by their first member; each structure joins the first
/// class whose representative matches it.
///
/// # Errors
///
/// Returns the errors of [`match_structures`].
pub fn group_structures(
    structures: &[Structure],
    options: &MatcherOptions,
) -> Result<Vec<Vec<usize>>, Error> {
    let mut groups: Vec<Vec<usize>> = Vec::new();
    let mut representatives: Vec<usize> = Vec::new();
    for (index, structure) in structures.iter().enumerate() {
        let mut found = None;
        for (group, representative) in representatives.iter().enumerate() {
            let Some(candidate) = structures.get(*representative) else {
                continue;
            };
            if match_structures(candidate, structure, options)?.matched {
                found = Some(group);
                break;
            }
        }
        match found {
            Some(group) => {
                if let Some(entries) = groups.get_mut(group) {
                    entries.push(index);
                }
            }
            None => {
                groups.push(vec![index]);
                representatives.push(index);
            }
        }
    }
    Ok(groups)
}

/// Interpolates between two matched structures.
///
/// # Errors
///
/// Returns the errors of [`match_structures`] when they do not match, or the
/// errors of the interpolation.
pub fn interpolate_matched(
    first: &Structure,
    second: &Structure,
    images: u32,
    options: &MatcherOptions,
) -> Result<Vec<Structure>, Error> {
    let outcome = match_structures(first, second, options)?;
    if !outcome.matched {
        return Err(Error::InvalidInput(
            "the structures do not match; interpolation needs a one-to-one mapping".to_owned(),
        ));
    }
    let start = prepare(first, options)?;
    let end = prepare(second, options)?;
    let mut ordered = Vec::with_capacity(start.atoms.len());
    for (index, atom) in start.atoms.iter().enumerate() {
        let Some(Some(target)) = outcome.mapping.get(index) else {
            return Err(Error::InvalidInput(
                "the match mapping is incomplete".to_owned(),
            ));
        };
        let Some(other) = end.atoms.get(*target) else {
            return Err(Error::InvalidInput(
                "the match mapping is out of range".to_owned(),
            ));
        };
        let cart = end.lattice.to_cart(other.frac);
        let frac = start.lattice.to_frac(cart);
        ordered.push(Site::new(
            atom.label.clone(),
            &atom.element,
            Lattice::wrap(frac),
        )?);
    }
    let mut builder = StructureBuilder::new(second.name(), start.lattice);
    for site in ordered {
        builder = builder.site(site);
    }
    let aligned = builder.build()?;
    let first_p1 = p1_structure(&start)?;
    xtalforge_core::interpolate(&first_p1, &aligned, images)
}

type BestMatch = (f64, [f64; 3], Vec<usize>, [[i32; 3]; 3]);

fn no_match() -> StructureMatch {
    StructureMatch {
        matched: false,
        rms: f64::INFINITY,
        mapping: Vec::new(),
        translation: [0.0; 3],
        lattice_mapping: [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        supercell: None,
        n_atoms: 0,
    }
}

fn validate(options: &MatcherOptions) -> Result<(), Error> {
    if !options.ltol.is_finite() || options.ltol <= 0.0 {
        return Err(Error::InvalidInput(
            "ltol must be positive and finite".to_owned(),
        ));
    }
    if !options.stol.is_finite() || options.stol <= 0.0 {
        return Err(Error::InvalidInput(
            "stol must be positive and finite".to_owned(),
        ));
    }
    if !options.angle_tol.is_finite() || options.angle_tol <= 0.0 {
        return Err(Error::InvalidInput(
            "angle_tol must be positive and finite".to_owned(),
        ));
    }
    Ok(())
}

fn expand(
    structure: &xtalforge_core::P1Cell,
    matrix: [[i32; 3]; 3],
) -> Result<xtalforge_core::P1Cell, Error> {
    let base = p1_structure(structure)?;
    let expanded = base.supercell_matrix(matrix.map(|row| row.map(f64::from)))?;
    expanded.p1()
}

fn map_cell(
    structure: &xtalforge_core::P1Cell,
    matrix: &[[i32; 3]; 3],
) -> Result<xtalforge_core::P1Cell, Error> {
    let rows = matrix.map(|row| row.map(f64::from));
    let lattice = structure.lattice.transform(rows)?;
    let inverse = lattice.inverse();
    let site_lattice = lattice;
    let mut builder = StructureBuilder::new("mapped", site_lattice);
    for atom in &structure.atoms {
        let cart = structure.lattice.to_cart(atom.frac);
        let frac = [
            cart[0] * inverse[0][0] + cart[1] * inverse[1][0] + cart[2] * inverse[2][0],
            cart[0] * inverse[0][1] + cart[1] * inverse[1][1] + cart[2] * inverse[2][1],
            cart[0] * inverse[0][2] + cart[1] * inverse[1][2] + cart[2] * inverse[2][2],
        ];
        builder = builder.site(Site::new(
            atom.label.clone(),
            &atom.element,
            Lattice::wrap(frac),
        )?);
    }
    builder.build()?.p1()
}

fn match_sites(
    first: &xtalforge_core::P1Cell,
    second: &xtalforge_core::P1Cell,
    options: &MatcherOptions,
) -> Option<([f64; 3], Vec<usize>, f64)> {
    let mut best: Option<([f64; 3], Vec<usize>, f64)> = None;
    let anchors = first.atoms.len().min(8);
    for anchor in 0..anchors {
        let Some(atom) = first.atoms.get(anchor) else {
            continue;
        };
        for candidate in &second.atoms {
            if !compatible(&atom.element, &candidate.element, options.comparator) {
                continue;
            }
            let translation = [
                atom.frac[0] - candidate.frac[0],
                atom.frac[1] - candidate.frac[1],
                atom.frac[2] - candidate.frac[2],
            ];
            let Some((mapping, _)) = assign(first, second, translation, options) else {
                continue;
            };
            let mut translation = refined_translation(first, second, translation, &mapping);
            let Some((mapping, _)) = assign(first, second, translation, options) else {
                continue;
            };
            translation = refined_translation(first, second, translation, &mapping);
            let Some((mapping, rms)) = assign(first, second, translation, options) else {
                continue;
            };
            if best.as_ref().is_none_or(|(_, _, current)| rms < *current) {
                best = Some((translation, mapping, rms));
            }
        }
    }
    best
}

fn refined_translation(
    first: &xtalforge_core::P1Cell,
    second: &xtalforge_core::P1Cell,
    translation: [f64; 3],
    mapping: &[usize],
) -> [f64; 3] {
    let mut sum = [0.0; 3];
    let mut count = 0usize;
    for (atom, &target) in first.atoms.iter().zip(mapping) {
        let Some(other) = second.atoms.get(target) else {
            continue;
        };
        let delta = [
            atom.frac[0] - (other.frac[0] + translation[0]),
            atom.frac[1] - (other.frac[1] + translation[1]),
            atom.frac[2] - (other.frac[2] + translation[2]),
        ];
        let (image, _) = first.lattice.minimum_image(delta);
        sum[0] += image[0];
        sum[1] += image[1];
        sum[2] += image[2];
        count += 1;
    }
    if count == 0 {
        return translation;
    }
    let scale = 1.0 / count as f64;
    [
        translation[0] + sum[0] * scale,
        translation[1] + sum[1] * scale,
        translation[2] + sum[2] * scale,
    ]
}

fn assign(
    first: &xtalforge_core::P1Cell,
    second: &xtalforge_core::P1Cell,
    translation: [f64; 3],
    options: &MatcherOptions,
) -> Option<(Vec<usize>, f64)> {
    if first.atoms.len() != second.atoms.len() || first.atoms.is_empty() {
        return None;
    }
    let n = first.atoms.len();
    let mut cost = vec![vec![1.0e6_f64; n]; n];
    for (source, atom) in first.atoms.iter().enumerate() {
        for (candidate, other) in second.atoms.iter().enumerate() {
            if !compatible(&atom.element, &other.element, options.comparator) {
                continue;
            }
            let delta = [
                atom.frac[0] - (other.frac[0] + translation[0]),
                atom.frac[1] - (other.frac[1] + translation[1]),
                atom.frac[2] - (other.frac[2] + translation[2]),
            ];
            let (_, distance) = first.lattice.minimum_image(delta);
            if distance <= options.stol {
                if let Some(slot) = cost.get_mut(source).and_then(|row| row.get_mut(candidate)) {
                    *slot = distance * distance;
                }
            }
        }
    }
    let assignment = hungarian(&cost);
    let mut mapping = Vec::with_capacity(n);
    let mut squared = 0.0;
    for (source, candidate) in assignment.into_iter().enumerate() {
        let value = cost
            .get(source)
            .and_then(|row| row.get(candidate))
            .copied()?;
        if value > options.stol * options.stol {
            return None;
        }
        mapping.push(candidate);
        squared += value;
    }
    let rms = (squared / n as f64).sqrt();
    Some((mapping, rms))
}

fn hungarian(cost: &[Vec<f64>]) -> Vec<usize> {
    let n = cost.len();
    let mut u = vec![0.0_f64; n + 1];
    let mut v = vec![0.0_f64; n + 1];
    let mut p = vec![0usize; n + 1];
    let mut way = vec![0usize; n + 1];
    for row in 1..=n {
        p[0] = row;
        let mut column = 0usize;
        let mut minimum = vec![f64::INFINITY; n + 1];
        let mut used = vec![false; n + 1];
        loop {
            used[column] = true;
            let current_row = p[column];
            let mut delta = f64::INFINITY;
            let mut next_column = 0usize;
            for candidate in 1..=n {
                if used[candidate] {
                    continue;
                }
                let value = cost[current_row - 1][candidate - 1] - u[current_row] - v[candidate];
                if value < minimum[candidate] {
                    minimum[candidate] = value;
                    way[candidate] = column;
                }
                if minimum[candidate] < delta {
                    delta = minimum[candidate];
                    next_column = candidate;
                }
            }
            for candidate in 0..=n {
                if used[candidate] {
                    u[p[candidate]] += delta;
                    v[candidate] -= delta;
                } else {
                    minimum[candidate] -= delta;
                }
            }
            column = next_column;
            if p[column] == 0 {
                break;
            }
        }
        while column != 0 {
            let previous = way[column];
            p[column] = p[previous];
            column = previous;
        }
    }
    let mut assignment = vec![0usize; n];
    for column in 1..=n {
        if let Some(slot) = assignment.get_mut(p[column].saturating_sub(1)) {
            *slot = column - 1;
        }
    }
    assignment
}

fn compatible(first: &str, second: &str, comparator: SpeciesComparator) -> bool {
    match comparator {
        SpeciesComparator::Exact => first == second,
        SpeciesComparator::Element => canonical(first) == canonical(second),
        SpeciesComparator::Ignore => true,
    }
}

fn canonical(element: &str) -> String {
    xtalforge_core::elements::element_by_symbol(element)
        .map(|info| info.symbol.clone())
        .unwrap_or_else(|_| element.to_owned())
}

fn p1_structure(cell: &xtalforge_core::P1Cell) -> Result<Structure, Error> {
    let mut builder = StructureBuilder::new("p1", cell.lattice);
    for atom in &cell.atoms {
        builder = builder.site(
            Site::new(atom.label.clone(), &atom.element, atom.frac)?
                .with_occupancy(atom.occupancy)?,
        );
    }
    builder.build()
}

/// Convenience wrapper returning the class of each structure.
///
/// # Errors
///
/// Returns the errors of [`group_structures`].
pub fn classify_structures(
    structures: &[Structure],
    options: &MatcherOptions,
) -> Result<BTreeMap<usize, Vec<usize>>, Error> {
    let groups = group_structures(structures, options)?;
    Ok(groups.into_iter().enumerate().collect())
}
