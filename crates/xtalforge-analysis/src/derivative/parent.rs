//! Parent-cell blocks, occupancy allocation and ordered-structure assembly.

use std::collections::BTreeMap;

use xtalforge_core::{Error, Lattice, Site, Structure, StructureBuilder};

use crate::disorder::{DisorderGroup, DisorderOccupant};

use super::{DerivativeMode, DerivativeOptions};

pub(super) struct ParentBlock {
    pub(super) frac: [f64; 3],
    pub(super) kind: BlockKind,
}

pub(super) enum BlockKind {
    Host { element: String },
    Disorder { species: Vec<String> },
}

pub(super) struct Parent {
    pub(super) lattice: Lattice,
    pub(super) blocks: Vec<ParentBlock>,
    pub(super) global_species: Vec<String>,
    pub(super) global_fractions: Vec<f64>,
}

impl Parent {
    pub(super) fn new(
        p1: &Structure,
        groups: &[DisorderGroup],
        options: &DerivativeOptions,
    ) -> Result<Self, Error> {
        let mut blocks = Vec::new();
        for site in p1.sites() {
            let in_group = groups.iter().any(|group| {
                group
                    .positions
                    .iter()
                    .any(|position| same_position(site.frac(), position.frac))
            });
            if !in_group {
                blocks.push(ParentBlock {
                    frac: site.frac(),
                    kind: BlockKind::Host {
                        element: site.element().to_owned(),
                    },
                });
            }
        }
        let mut amounts: BTreeMap<String, f64> = BTreeMap::new();
        let mut species_lists: Vec<Vec<String>> = Vec::new();
        for group in groups {
            let occupants = positive_occupants(group, options.concentration_tolerance);
            if occupants.len() < 2 {
                return Err(Error::InvalidInput(
                    "each disorder group needs at least two species with occupancy".to_owned(),
                ));
            }
            let total: f64 = occupants.iter().map(|occupant| occupant.occupancy).sum();
            if total <= 0.0 {
                return Err(Error::InvalidInput(
                    "the disorder group has no occupancy".to_owned(),
                ));
            }
            let species: Vec<String> = occupants
                .iter()
                .map(|occupant| occupant.element.clone())
                .collect();
            for occupant in &occupants {
                *amounts.entry(occupant.element.clone()).or_default() += occupant.occupancy;
            }
            let Some(position) = group.positions.first() else {
                return Err(Error::InvalidInput(
                    "derivative enumeration needs one position per disorder group".to_owned(),
                ));
            };
            species_lists.push(species.clone());
            blocks.push(ParentBlock {
                frac: position.frac,
                kind: BlockKind::Disorder { species },
            });
        }
        let total: f64 = amounts.values().sum();
        if total <= 0.0 {
            return Err(Error::InvalidInput(
                "the disorder groups have no occupancy".to_owned(),
            ));
        }
        let global_species: Vec<String> = amounts.keys().cloned().collect();
        let global_fractions: Vec<f64> = amounts.values().map(|value| value / total).collect();
        if options.mode == DerivativeMode::Part {
            let first = species_lists.first().cloned().unwrap_or_default();
            if species_lists.iter().any(|list| *list != first) {
                return Err(Error::InvalidInput(
                    "part labeling requires every disorder group to share the same species"
                        .to_owned(),
                ));
            }
        }
        Ok(Self {
            lattice: *p1.lattice(),
            blocks,
            global_species,
            global_fractions,
        })
    }
}

pub(super) fn host_without_groups(
    p1: &Structure,
    groups: &[DisorderGroup],
) -> Result<Structure, Error> {
    let mut builder = StructureBuilder::new(p1.name(), *p1.lattice());
    for site in p1.sites() {
        let disordered = groups.iter().any(|group| {
            group
                .positions
                .iter()
                .any(|position| same_position(site.frac(), position.frac))
        });
        if !disordered {
            builder = builder.site(site.clone());
        }
    }
    builder.build()
}

pub(super) fn positive_occupants(group: &DisorderGroup, tolerance: f64) -> Vec<DisorderOccupant> {
    group
        .aggregate_occupants()
        .into_iter()
        .filter(|occupant| occupant.occupancy > tolerance)
        .collect()
}

pub(super) fn allocate_counts(
    fractions: &[f64],
    sites: usize,
    options: &DerivativeOptions,
) -> Option<Vec<usize>> {
    let mut counts = vec![0usize; fractions.len()];
    let mut remainders: Vec<(f64, usize)> = Vec::new();
    let mut assigned = 0usize;
    for (index, fraction) in fractions.iter().enumerate() {
        if *fraction <= options.concentration_tolerance {
            continue;
        }
        let exact = fraction * sites as f64;
        let floor = exact.floor() as usize;
        if let Some(slot) = counts.get_mut(index) {
            *slot = floor;
        }
        assigned += floor;
        remainders.push((exact - floor as f64, index));
    }
    remainders.sort_by(|first, second| {
        second
            .0
            .partial_cmp(&first.0)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| first.1.cmp(&second.1))
    });
    let mut remaining = sites.saturating_sub(assigned);
    for (_, index) in &remainders {
        if remaining == 0 {
            break;
        }
        if let Some(slot) = counts.get_mut(*index) {
            *slot += 1;
            remaining -= 1;
        }
    }
    for (fraction, count) in fractions.iter().zip(&counts) {
        if *fraction > options.concentration_tolerance && *count == 0 {
            return None;
        }
    }
    Some(counts)
}

pub(super) fn build_ordered(
    host: &Structure,
    positions: &[[f64; 3]],
    decoration: &[String],
) -> Result<Structure, Error> {
    let mut builder = StructureBuilder::new(host.name(), *host.lattice());
    for site in host.sites() {
        builder = builder.site(site.clone());
    }
    for (index, (frac, species)) in positions.iter().zip(decoration).enumerate() {
        builder = builder.site(Site::new(
            format!("{species}{}", index + 1),
            species,
            *frac,
        )?);
    }
    builder.build()
}

pub(super) fn same_position(first: [f64; 3], second: [f64; 3]) -> bool {
    let delta = [
        first[0] - second[0],
        first[1] - second[1],
        first[2] - second[2],
    ];
    delta.iter().all(|value| {
        let wrapped = value - value.round();
        wrapped.abs() < 1e-5
    })
}
