#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed-size numeric kernels

//! Orderings of partial occupancies (Task 9.5.2).
//!
//! A disordered position carries species with partial occupancies. The module
//! expands the disordered sites into a supercell, groups sites with the same
//! occupancy composition (as pymatgen `OrderDisorderedStructureTransformation`
//! does), rounds the summed occupancies to integer counts, enumerates the
//! symmetry-distinct decorations and ranks them by Ewald energy.

use serde::{Deserialize, Serialize};

use xtalforge_core::{Error, Structure};
use xtalforge_symmetry::{MatcherOptions, match_structures};

mod magnetic;
mod occupancy;

pub use magnetic::{
    MagneticOrdering, MagneticOrderingKind, MagneticOrderingOptions, magnetic_orderings,
    magnetic_orderings_in_supercell,
};

use crate::disorder::disorder_groups;
use crate::ewald::{EwaldOptions, ewald_energy};
use occupancy::{
    GroupAssignment, build_composition_groups, build_ordered, combine_groups, element_charges,
    enumerate_group, split_host_and_templates,
};

/// One ordered decoration.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Ordering {
    /// Ordered P1 structure.
    pub structure: Structure,
    /// Ewald energy in eV; `None` when the decoration is not charge neutral.
    pub energy: Option<f64>,
    /// Species chosen for each disordered position, in enumeration order.
    /// An empty string marks a vacancy when the rounded occupancy leaves one.
    pub assignment: Vec<String>,
}

/// Options for [`orderings`].
#[derive(Debug, Clone, PartialEq)]
pub struct OrderingOptions {
    /// Supercell repeats.
    pub supercell: [u32; 3],
    /// Maximum number of decorations to evaluate.
    pub max_orderings: usize,
    /// Ewald options.
    pub ewald: EwaldOptions,
}

impl Default for OrderingOptions {
    fn default() -> Self {
        Self {
            supercell: [1, 1, 1],
            max_orderings: 256,
            ewald: EwaldOptions::default(),
        }
    }
}

/// Enumerates the decorations of the disordered sites of a structure.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a structure without partial occupancies,
/// a zero supercell, a bad option, or occupancy totals that cannot be rounded
/// to a cell composition within 0.25.
pub fn orderings(structure: &Structure, options: &OrderingOptions) -> Result<Vec<Ordering>, Error> {
    if options.supercell.contains(&0) {
        return Err(Error::InvalidInput(
            "ordering supercell repeats must be positive".to_owned(),
        ));
    }
    if options.max_orderings == 0 {
        return Err(Error::InvalidInput(
            "max_orderings must be positive".to_owned(),
        ));
    }
    let p1 = structure.as_p1()?;
    let groups = disorder_groups(&p1)?;
    let (host, templates) = split_host_and_templates(&p1, &groups)?;
    if templates.is_empty() {
        return Err(Error::InvalidInput(
            "the structure has no partial occupancies to order".to_owned(),
        ));
    }
    let [na, nb, nc] = options.supercell;
    let host_supercell = host.supercell(na, nb, nc)?;
    let mut positions: Vec<[f64; 3]> = Vec::new();
    let mut compositions: Vec<Vec<(String, f64)>> = Vec::new();
    for template in &templates {
        for cell_a in 0..na {
            for cell_b in 0..nb {
                for cell_c in 0..nc {
                    let frac = [
                        (template.frac[0] + f64::from(cell_a)) / f64::from(na),
                        (template.frac[1] + f64::from(cell_b)) / f64::from(nb),
                        (template.frac[2] + f64::from(cell_c)) / f64::from(nc),
                    ];
                    positions.push(frac);
                    compositions.push(template.occupants.clone());
                }
            }
        }
    }
    let composition_groups = build_composition_groups(&compositions)?;
    let mut group_lists: Vec<Vec<GroupAssignment>> = Vec::new();
    for group in &composition_groups {
        let mut choices: Vec<(Option<String>, usize)> = group
            .species
            .iter()
            .map(|(species, count)| (Some(species.clone()), *count))
            .collect();
        if group.vacancies > 0 {
            choices.push((None, group.vacancies));
        }
        let mut remaining: Vec<usize> = choices.iter().map(|(_, count)| *count).collect();
        let mut assignments = Vec::new();
        enumerate_group(
            &group.sites,
            &choices,
            &mut remaining,
            0,
            &mut Vec::new(),
            &mut assignments,
            options.max_orderings,
        );
        group_lists.push(assignments);
    }
    let mut all_assignments: Vec<Vec<Option<String>>> = Vec::new();
    let mut current = vec![None; positions.len()];
    combine_groups(
        &group_lists,
        0,
        &mut current,
        &mut all_assignments,
        options.max_orderings,
    );
    let sample = all_assignments
        .first()
        .map(|assignment| build_ordered(&host_supercell, &positions, assignment))
        .transpose()?;
    let charges = element_charges(structure, &host, &templates, sample.as_ref())?;
    let matcher = MatcherOptions {
        ltol: 0.05,
        stol: 0.1,
        angle_tol: 1.0,
        ..MatcherOptions::default()
    };
    let mut results: Vec<Ordering> = Vec::new();
    for assignment in all_assignments {
        let ordered = build_ordered(&host_supercell, &positions, &assignment)?;
        let mut duplicate = false;
        for existing in &results {
            if match_structures(&existing.structure, &ordered, &matcher)?.matched {
                duplicate = true;
                break;
            }
        }
        if duplicate {
            continue;
        }
        let charge_vector: Vec<f64> = ordered
            .p1()?
            .atoms
            .iter()
            .map(|atom| charges.get(&atom.element).copied().unwrap_or(0.0))
            .collect();
        let energy = ewald_energy(&ordered, &charge_vector, &options.ewald).ok();
        results.push(Ordering {
            structure: ordered,
            energy,
            assignment: assignment
                .into_iter()
                .map(|choice| choice.unwrap_or_default())
                .collect(),
        });
    }
    results.sort_by(|first, second| match (first.energy, second.energy) {
        (Some(a), Some(b)) => a.partial_cmp(&b).unwrap_or(std::cmp::Ordering::Equal),
        (Some(_), None) => std::cmp::Ordering::Less,
        (None, Some(_)) => std::cmp::Ordering::Greater,
        (None, None) => std::cmp::Ordering::Equal,
    });
    Ok(results)
}
