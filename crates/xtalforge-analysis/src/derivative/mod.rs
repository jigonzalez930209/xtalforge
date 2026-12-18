//! Derivative-structure enumeration (Task 19.2.2).
//!
//! The enumeration combines Hermite-normal-form supercells with symmetry-group
//! orbit reduction. Each supercell is represented by one Hermite-normal-form
//! matrix per lattice point-group orbit; decorations are then filtered by the
//! stabilizer of that supercell and by the superperiodicity check, matching the
//! enumlib convention used by the Hart-Forcade tables.
//!
//! Three labeling modes are available:
//!
//! * [`DerivativeMode::Occupancy`] fixes the global composition from the
//!   partial occupancies (largest-remainder allocation);
//! * [`DerivativeMode::Full`] enumerates every decoration of the allowed
//!   species, keeping pure cells and treating species as distinct;
//! * [`DerivativeMode::Part`] requires every species to appear and identifies
//!   species permutations, matching the published Hart-Forcade tables.
//!
//! No random seed is used, so repeating a call returns the same list in the
//! same order.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use xtalforge_core::{Error, Structure};

use crate::disorder::disorder_groups;

mod group;
mod hnf;
mod parent;
mod symmetry;

use group::enumerate_supercell;
pub use hnf::{MAX_HNF_INDEX, hnf_supercells};
use hnf::{canonical_hnf_orbit, lattice_point_group, orbit_representatives};
use parent::{Parent, host_without_groups};
use symmetry::parent_operations;

/// Which decorations are enumerated and how species labels are compared.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum DerivativeMode {
    /// Fixed global composition derived from the site occupancies (default).
    #[default]
    Occupancy,
    /// Every assignment of the allowed species, including pure cells, with
    /// species labels kept distinct.
    Full,
    /// Every assignment that uses every species, with permutations of species
    /// labels identified (the enumlib `part` and Hart-Forcade convention).
    Part,
}

impl DerivativeMode {
    /// Parses the lowercase mode name used on the CLI and bindings.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidInput`] for an unknown name.
    pub fn parse(text: &str) -> Result<Self, Error> {
        match text {
            "occupancy" => Ok(Self::Occupancy),
            "full" => Ok(Self::Full),
            "part" => Ok(Self::Part),
            _ => Err(Error::InvalidInput(format!(
                "unknown derivative mode {text:?}; expected occupancy, full or part"
            ))),
        }
    }

    /// Lowercase mode name used on the CLI and bindings.
    #[must_use]
    pub const fn name(self) -> &'static str {
        match self {
            Self::Occupancy => "occupancy",
            Self::Full => "full",
            Self::Part => "part",
        }
    }
}

/// Options for [`derivative_structures`].
#[derive(Debug, Clone, PartialEq)]
pub struct DerivativeOptions {
    /// Smallest supercell index, inclusive.
    pub min_index: u32,
    /// Largest supercell index, inclusive.
    pub max_index: u32,
    /// Maximum number of symmetry-distinct derivatives returned.
    pub max_structures: usize,
    /// Maximum number of candidate decorations generated overall.
    pub max_candidates: usize,
    /// Occupancy below which a species is treated as absent.
    pub concentration_tolerance: f64,
    /// Labeling convention.
    pub mode: DerivativeMode,
    /// Explicit transformation matrices; when non-empty, the index range is
    /// ignored and these matrices are used in the given order.
    pub matrices: Vec<[[i32; 3]; 3]>,
    /// Matcher tolerance carried for compatibility with Phase 19 callers.
    pub matcher: xtalforge_symmetry::MatcherOptions,
}

impl Default for DerivativeOptions {
    fn default() -> Self {
        Self {
            min_index: 1,
            max_index: 4,
            max_structures: 64,
            max_candidates: 100_000,
            concentration_tolerance: 1e-6,
            mode: DerivativeMode::Occupancy,
            matrices: Vec::new(),
            matcher: xtalforge_symmetry::MatcherOptions {
                ltol: 0.05,
                stol: 0.1,
                angle_tol: 1.0,
                allow_supercell: false,
                ..xtalforge_symmetry::MatcherOptions::default()
            },
        }
    }
}

/// One symmetry-distinct derivative structure.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct DerivativeStructure {
    /// Ordered supercell.
    pub supercell: Structure,
    /// HNF matrix whose rows are the new lattice vectors in the parent basis.
    pub matrix: [[i32; 3]; 3],
    /// Species assigned to each disordered position, in the cell order.
    pub decoration: Vec<String>,
    /// Number of symmetry operations of the ordered cell, including identity.
    pub symmetry_count: usize,
}

/// Enumerates symmetry-distinct derivative structures of a disordered cell.
///
/// In [`DerivativeMode::Occupancy`] the composition of the whole disordered
/// sublattice comes from the summed occupancies of each species. Counts in a
/// supercell follow the largest-remainder rule; a supercell too small for every
/// species is skipped. In [`DerivativeMode::Full`] and
/// [`DerivativeMode::Part`] the occupancies only determine the allowed species
/// of each disorder group; `Part` needs every disorder group to share the same
/// species set. A group must have one fractional position (split disorder
/// groups are rejected) and at least two species with positive occupancy. When
/// [`DerivativeOptions::matrices`] is non-empty it replaces the HNF index
/// range.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a structure without partial occupancy,
/// a split or single-species group, an inconsistent `Part` species set, or
/// invalid options, or the errors of the supercell construction and the
/// symmetry search.
pub fn derivative_structures(
    structure: &Structure,
    options: &DerivativeOptions,
) -> Result<Vec<DerivativeStructure>, Error> {
    validate_options(options)?;
    let groups = disorder_groups(structure)?;
    if groups.is_empty() {
        return Err(Error::InvalidInput(
            "the structure has no partial occupancy to decorate".to_owned(),
        ));
    }
    if groups.iter().any(|group| group.positions.len() != 1) {
        return Err(Error::InvalidInput(
            "derivative enumeration needs one position per disorder group".to_owned(),
        ));
    }
    let p1 = structure.as_p1()?;
    let parent = Parent::new(&p1, &groups, options)?;
    let host = host_without_groups(&p1, &groups)?;
    let rotations = lattice_point_group(&parent.lattice)?;
    let matrices = if options.matrices.is_empty() {
        let mut all = Vec::new();
        for index in options.min_index..=options.max_index {
            all.extend(orbit_representatives(index, &rotations)?);
        }
        all
    } else {
        let mut seen: BTreeSet<[[i32; 3]; 3]> = BTreeSet::new();
        let mut kept = Vec::new();
        for matrix in &options.matrices {
            let determinant = determinant(*matrix);
            let key = if determinant > 0 {
                canonical_hnf_orbit(*matrix, &rotations).unwrap_or(*matrix)
            } else {
                *matrix
            };
            if seen.insert(key) {
                kept.push(*matrix);
            }
        }
        kept
    };
    let operations = parent_operations(&parent)?;
    let mut results: Vec<DerivativeStructure> = Vec::new();
    let mut generated = 0usize;
    for matrix in matrices {
        if results.len() >= options.max_structures || generated >= options.max_candidates {
            break;
        }
        let host_supercell = host.supercell_matrix(matrix.map(|row| row.map(f64::from)))?;
        enumerate_supercell(
            &parent,
            &operations,
            matrix,
            &host_supercell,
            options,
            &mut results,
            &mut generated,
        )?;
    }
    Ok(results)
}

fn validate_options(options: &DerivativeOptions) -> Result<(), Error> {
    if options.matrices.is_empty() {
        if options.min_index == 0 || options.max_index < options.min_index {
            return Err(Error::InvalidInput(format!(
                "HNF index range must satisfy 1 <= min <= max, got {}..{}",
                options.min_index, options.max_index
            )));
        }
        if options.max_index > MAX_HNF_INDEX {
            return Err(Error::InvalidInput(format!(
                "HNF index must not exceed {MAX_HNF_INDEX}, got {}",
                options.max_index
            )));
        }
    }
    if options.max_structures == 0 || options.max_candidates == 0 {
        return Err(Error::InvalidInput(
            "derivative max_structures and max_candidates must be positive".to_owned(),
        ));
    }
    if !options.concentration_tolerance.is_finite() || options.concentration_tolerance < 0.0 {
        return Err(Error::InvalidInput(
            "the concentration tolerance must be non-negative and finite".to_owned(),
        ));
    }
    Ok(())
}
fn determinant(matrix: [[i32; 3]; 3]) -> i64 {
    let [[a, b, c], [d, e, f], [g, h, i]] = matrix;
    i64::from(a) * (i64::from(e) * i64::from(i) - i64::from(f) * i64::from(h))
        - i64::from(b) * (i64::from(d) * i64::from(i) - i64::from(f) * i64::from(g))
        + i64::from(c) * (i64::from(d) * i64::from(h) - i64::from(e) * i64::from(g))
}
