//! General multicomponent SQS over any number of disorder groups and split
//! positions (Task 23.2.9).
//!
//! Each disorder group is one sublattice with its own species and fractions.
//! The correlation of a cluster is the average product of the site-centred
//! occupation variable of the active (first) species of each site's group;
//! random decorations have expectation zero and the same pair, triplet and
//! quadruplet shells as the single-sublattice model.

use std::collections::BTreeSet;

use xtalforge_core::{Error, Site, Structure, StructureBuilder};

use crate::cluster_expansion::{
    ClusterCorrelations, ClusterExpansionOptions, ClusterLattice, ClusterShellData,
    build_cluster_model,
};
use crate::disorder::DisorderGroup;

use super::support::{SplitMix64, allocate_counts, host_without_positions};
use super::{MulticomponentSqsOptions, MulticomponentSqsResult, evaluate, report_shells, targets};

type RawGroup = (Vec<[f64; 3]>, Vec<String>, Vec<f64>);

struct GroupData {
    positions: Vec<[f64; 3]>,
    fractions: Vec<f64>,
    global_indices: Vec<usize>,
    active: Option<(usize, f64)>,
}

pub(super) fn multicomponent_sqs_groups(
    structure: &Structure,
    options: &MulticomponentSqsOptions,
    groups: &[DisorderGroup],
) -> Result<MulticomponentSqsResult, Error> {
    let mut labels_union = BTreeSet::new();
    let mut raw: Vec<RawGroup> = Vec::new();
    for group in groups {
        if group.positions.is_empty() {
            return Err(Error::InvalidInput(
                "the disorder group has no position".to_owned(),
            ));
        }
        let occupants: Vec<_> = group
            .aggregate_occupants()
            .into_iter()
            .filter(|occupant| occupant.occupancy > options.concentration_tolerance)
            .collect();
        if occupants.is_empty() {
            return Err(Error::InvalidInput(
                "a disorder group has no species with occupancy".to_owned(),
            ));
        }
        let total: f64 = occupants.iter().map(|occupant| occupant.occupancy).sum();
        if total <= 0.0 {
            return Err(Error::InvalidInput(
                "the disorder group has no occupancy".to_owned(),
            ));
        }
        let labels: Vec<String> = occupants
            .iter()
            .map(|occupant| occupant.element.clone())
            .collect();
        let fractions: Vec<f64> = occupants
            .iter()
            .map(|occupant| occupant.occupancy / total)
            .collect();
        for label in &labels {
            labels_union.insert(label.clone());
        }
        let positions = group
            .positions
            .iter()
            .map(|position| position.frac)
            .collect();
        raw.push((positions, labels, fractions));
    }
    let species: Vec<String> = labels_union.into_iter().collect();
    let mut data: Vec<GroupData> = Vec::with_capacity(raw.len());
    for (positions, labels, fractions) in raw {
        let global_indices: Vec<usize> = labels
            .iter()
            .filter_map(|label| species.iter().position(|candidate| candidate == label))
            .collect();
        if global_indices.len() != labels.len() {
            return Err(Error::InvalidInput(
                "the SQS species list is inconsistent".to_owned(),
            ));
        }
        let active = if labels.len() > 1 {
            global_indices
                .first()
                .copied()
                .zip(fractions.first().copied())
        } else {
            None
        };
        data.push(GroupData {
            positions,
            fractions,
            global_indices,
            active,
        });
    }
    let p1 = structure.as_p1()?;
    let all_positions: Vec<[f64; 3]> = data
        .iter()
        .flat_map(|group| group.positions.iter().copied())
        .collect();
    let host = host_without_positions(&p1, &all_positions)?;
    let [na, nb, nc] = options.supercell;
    let host = host.supercell(na, nb, nc)?;
    let cells = na * nb * nc;
    let group_sites: Vec<usize> = data
        .iter()
        .map(|group| group.positions.len() * cells as usize)
        .collect();
    let total_sites: usize = group_sites.iter().sum();
    let mut positions = Vec::with_capacity(total_sites);
    let mut site_groups = Vec::with_capacity(total_sites);
    for cell_a in 0..na {
        for cell_b in 0..nb {
            for cell_c in 0..nc {
                for (group_index, group) in data.iter().enumerate() {
                    for frac in &group.positions {
                        positions.push([
                            (frac[0] + f64::from(cell_a)) / f64::from(na),
                            (frac[1] + f64::from(cell_b)) / f64::from(nb),
                            (frac[2] + f64::from(cell_c)) / f64::from(nc),
                        ]);
                        site_groups.push(group_index);
                    }
                }
            }
        }
    }
    let mut rng = SplitMix64::new(options.seed);
    let mut local_assignments = Vec::with_capacity(data.len());
    for (group_index, group) in data.iter().enumerate() {
        let sites = group_sites.get(group_index).copied().unwrap_or(0);
        let Some(counts) = allocate_counts(&group.fractions, sites, options) else {
            return Err(Error::InvalidInput(
                "the supercell is too small for every SQS species".to_owned(),
            ));
        };
        let mut assignment = Vec::with_capacity(sites);
        for (local, count) in counts.iter().enumerate() {
            for _ in 0..*count {
                assignment.push(local);
            }
        }
        rng.shuffle(&mut assignment);
        local_assignments.push(assignment);
    }
    let mut cursors = vec![0_usize; data.len()];
    let mut assignment = Vec::with_capacity(positions.len());
    for group_index in &site_groups {
        let Some(cursor) = cursors.get_mut(*group_index) else {
            continue;
        };
        let local = local_assignments
            .get(*group_index)
            .and_then(|list| list.get(*cursor))
            .copied()
            .unwrap_or(0);
        *cursor += 1;
        let global = data
            .get(*group_index)
            .and_then(|group| group.global_indices.get(local))
            .copied()
            .unwrap_or(0);
        assignment.push(global);
    }
    let mut global_fractions = vec![0.0_f64; species.len()];
    for (group_index, group) in data.iter().enumerate() {
        let weight =
            group_sites.get(group_index).copied().unwrap_or(0) as f64 / total_sites.max(1) as f64;
        for (local, fraction) in group.fractions.iter().enumerate() {
            if let Some(&global) = group.global_indices.get(local)
                && let Some(slot) = global_fractions.get_mut(global)
            {
                *slot += fraction * weight;
            }
        }
    }
    let cluster_lattice = ClusterLattice::new(
        *host.lattice(),
        positions.clone(),
        species.clone(),
        global_fractions.clone(),
    )?;
    let cluster_options = ClusterExpansionOptions {
        cutoff: options.cutoff,
        max_order: options.max_order,
        distance_tolerance: options.distance_tolerance,
        max_clusters: options.max_clusters,
    };
    let model = build_cluster_model(&cluster_lattice, &cluster_options)?;
    let pair_targets = targets(&options.pair_targets, model.pair.len(), "pair")?;
    let triplet_targets = targets(&options.triplet_targets, model.triplet.len(), "triplet")?;
    let quadruplet_targets = targets(
        &options.quadruplet_targets,
        model.quadruplet.len(),
        "quadruplet",
    )?;
    let active: Vec<Option<(usize, f64)>> = site_groups
        .iter()
        .map(|index| data.get(*index).and_then(|group| group.active))
        .collect();
    let mut correlations = correlations_for_sites(&model, &assignment, &active);
    let mut objective = evaluate(
        &correlations,
        &pair_targets,
        &triplet_targets,
        &quadruplet_targets,
        options,
    );
    let mut group_site_indices: Vec<Vec<usize>> = vec![Vec::new(); data.len()];
    for (site, group_index) in site_groups.iter().enumerate() {
        if let Some(sites) = group_site_indices.get_mut(*group_index) {
            sites.push(site);
        }
    }
    let mut accepted = 0_usize;
    let mut attempted = 0_usize;
    for _ in 0..options.iterations {
        if positions.len() < 2 {
            break;
        }
        let first = (rng.next_u64() % positions.len() as u64) as usize;
        let group_index = site_groups.get(first).copied().unwrap_or(0);
        let Some(sites) = group_site_indices.get(group_index) else {
            continue;
        };
        if sites.len() < 2 {
            continue;
        }
        let second = sites
            .get((rng.next_u64() % sites.len() as u64) as usize)
            .copied()
            .unwrap_or(first);
        if assignment.get(first).copied() == assignment.get(second).copied() {
            continue;
        }
        attempted += 1;
        assignment.swap(first, second);
        let candidate_correlations = correlations_for_sites(&model, &assignment, &active);
        let candidate = evaluate(
            &candidate_correlations,
            &pair_targets,
            &triplet_targets,
            &quadruplet_targets,
            options,
        );
        if candidate + 1e-12 < objective {
            correlations = candidate_correlations;
            objective = candidate;
            accepted += 1;
        } else {
            assignment.swap(first, second);
        }
    }
    let pair_shells = report_shells(&model.pair, &correlations.pair, &pair_targets)?;
    let triplet_shells = report_shells(&model.triplet, &correlations.triplet, &triplet_targets)?;
    let quadruplet_shells = report_shells(
        &model.quadruplet,
        &correlations.quadruplet,
        &quadruplet_targets,
    )?;
    let mut labels = Vec::with_capacity(assignment.len());
    for index in &assignment {
        let Some(label) = species.get(*index) else {
            return Err(Error::InvalidInput(
                "the SQS assignment references an unknown species".to_owned(),
            ));
        };
        labels.push(label.clone());
    }
    let mut builder = StructureBuilder::new("sqs", *host.lattice());
    for site in host.sites() {
        builder = builder.site(site.clone());
    }
    for (index, (frac, label)) in positions.iter().zip(&labels).enumerate() {
        builder = builder.site(Site::new(format!("{label}{}", index + 1), label, *frac)?);
    }
    Ok(MulticomponentSqsResult {
        structure: builder.build()?,
        assignment: labels,
        species,
        fractions: global_fractions,
        pair_shells,
        triplet_shells,
        quadruplet_shells,
        objective,
        accepted,
        attempted,
    })
}

fn correlations_for_sites(
    model: &crate::cluster_expansion::ClusterModel,
    assignment: &[usize],
    active: &[Option<(usize, f64)>],
) -> ClusterCorrelations {
    let values: Vec<f64> = assignment
        .iter()
        .zip(active)
        .map(|(&species, info)| match info {
            Some((active_species, fraction)) => {
                if species == *active_species {
                    1.0 - fraction
                } else {
                    -fraction
                }
            }
            None => 0.0,
        })
        .collect();
    ClusterCorrelations {
        pair: shell_values(&model.pair, &values),
        triplet: shell_values(&model.triplet, &values),
        quadruplet: shell_values(&model.quadruplet, &values),
    }
}

fn shell_values(shells: &[ClusterShellData], values: &[f64]) -> Vec<f64> {
    shells
        .iter()
        .map(|shell| {
            if shell.clusters.is_empty() {
                return 0.0;
            }
            let mut total = 0.0_f64;
            for cluster in &shell.clusters {
                let mut product = 1.0_f64;
                for &site in cluster {
                    product *= values.get(site).copied().unwrap_or(0.0);
                }
                total += product;
            }
            total / shell.clusters.len() as f64
        })
        .collect()
}
