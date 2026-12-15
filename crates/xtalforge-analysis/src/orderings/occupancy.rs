//! Occupancy grouping and ordered-structure assembly for [`super::orderings`].

use std::collections::BTreeMap;

use xtalforge_core::{Error, Site, Structure, StructureBuilder};

use crate::bvs::BvsOptions;
use crate::disorder::DisorderGroup;
use crate::oxidation::oxidation_states;

pub(super) type Composition = Vec<(String, f64)>;
pub(super) type GroupAssignment = Vec<(usize, Option<String>)>;

pub(super) const OCCUPANCY_TOLERANCE: f64 = 0.25;
const COMPOSITION_TOLERANCE: f64 = 1e-6;

pub(super) struct DisorderedTemplate {
    pub(super) frac: [f64; 3],
    pub(super) occupants: Vec<(String, f64)>,
}

pub(super) struct CompositionGroup {
    pub(super) sites: Vec<usize>,
    pub(super) species: Vec<(String, usize)>,
    pub(super) vacancies: usize,
}

pub(super) fn split_host_and_templates(
    p1: &Structure,
    groups: &[DisorderGroup],
) -> Result<(Structure, Vec<DisorderedTemplate>), Error> {
    let mut templates = Vec::new();
    for group in groups {
        for position in &group.positions {
            let occupants: Vec<(String, f64)> = position
                .occupants
                .iter()
                .filter(|occupant| occupant.occupancy > COMPOSITION_TOLERANCE)
                .map(|occupant| (occupant.element.clone(), occupant.occupancy))
                .collect();
            if occupants.len() >= 2 {
                templates.push(DisorderedTemplate {
                    frac: position.frac,
                    occupants,
                });
            }
        }
    }
    let mut builder = StructureBuilder::new(p1.name(), *p1.lattice());
    for site in p1.sites() {
        let in_template = templates.iter().any(|template| {
            let delta = [
                site.frac()[0] - template.frac[0],
                site.frac()[1] - template.frac[1],
                site.frac()[2] - template.frac[2],
            ];
            delta.iter().all(|value| {
                let wrapped = value - value.round();
                wrapped.abs() < 1e-5
            })
        });
        if !in_template {
            builder = builder.site(site.clone());
        }
    }
    Ok((builder.build()?, templates))
}

fn same_composition(first: &[(String, f64)], second: &[(String, f64)]) -> bool {
    if first.len() != second.len() {
        return false;
    }
    first
        .iter()
        .zip(second)
        .all(|((left, a), (right, b))| left == right && (a - b).abs() <= COMPOSITION_TOLERANCE)
}

pub(super) fn build_composition_groups(
    compositions: &[Composition],
) -> Result<Vec<CompositionGroup>, Error> {
    let mut raw: Vec<(Composition, Vec<usize>)> = Vec::new();
    for (site, composition) in compositions.iter().enumerate() {
        if let Some((_, sites)) = raw
            .iter_mut()
            .find(|(existing, _)| same_composition(existing, composition))
        {
            sites.push(site);
        } else {
            raw.push((composition.clone(), vec![site]));
        }
    }
    let mut groups = Vec::new();
    for (_composition, sites) in raw {
        let mut elements: BTreeMap<String, f64> = BTreeMap::new();
        for site in &sites {
            for (element, occupancy) in &compositions[*site] {
                *elements.entry(element.clone()).or_default() += occupancy;
            }
        }
        let mut species = Vec::new();
        let mut assigned = 0usize;
        for (element, amount) in elements {
            let rounded = amount.round();
            if (amount - rounded).abs() > OCCUPANCY_TOLERANCE || rounded < 0.0 {
                return Err(Error::InvalidInput(
                    "occupancy fractions are not consistent with the size of the unit cell"
                        .to_owned(),
                ));
            }
            let count = rounded as usize;
            assigned += count;
            if count > 0 {
                species.push((element, count));
            }
        }
        if assigned > sites.len() {
            return Err(Error::InvalidInput(
                "rounded occupancies exceed the number of sites in a group".to_owned(),
            ));
        }
        groups.push(CompositionGroup {
            vacancies: sites.len() - assigned,
            sites,
            species,
        });
    }
    // Keep composition order deterministic by the first site of each group.
    groups.sort_by_key(|group| group.sites.first().copied().unwrap_or(usize::MAX));
    Ok(groups)
}

pub(super) fn enumerate_group(
    sites: &[usize],
    choices: &[(Option<String>, usize)],
    remaining: &mut [usize],
    position: usize,
    current: &mut Vec<(usize, Option<String>)>,
    output: &mut Vec<GroupAssignment>,
    limit: usize,
) {
    if output.len() >= limit {
        return;
    }
    if position == sites.len() {
        output.push(current.clone());
        return;
    }
    let site = sites[position];
    for (choice_index, (species, _)) in choices.iter().enumerate() {
        if remaining[choice_index] == 0 {
            continue;
        }
        remaining[choice_index] -= 1;
        current.push((site, species.clone()));
        enumerate_group(
            sites,
            choices,
            remaining,
            position + 1,
            current,
            output,
            limit,
        );
        current.pop();
        remaining[choice_index] += 1;
        if output.len() >= limit {
            return;
        }
    }
}

pub(super) fn combine_groups(
    group_lists: &[Vec<GroupAssignment>],
    group_index: usize,
    current: &mut [Option<String>],
    output: &mut Vec<Vec<Option<String>>>,
    limit: usize,
) {
    if output.len() >= limit {
        return;
    }
    let Some(list) = group_lists.get(group_index) else {
        output.push(current.to_vec());
        return;
    };
    for assignment in list {
        for (site, species) in assignment {
            current[*site] = species.clone();
        }
        combine_groups(group_lists, group_index + 1, current, output, limit);
        if output.len() >= limit {
            return;
        }
    }
}

pub(super) fn build_ordered(
    host: &Structure,
    positions: &[[f64; 3]],
    assignment: &[Option<String>],
) -> Result<Structure, Error> {
    let mut builder = StructureBuilder::new(host.name(), *host.lattice());
    for site in host.sites() {
        builder = builder.site(site.clone());
    }
    for (index, (frac, choice)) in positions.iter().zip(assignment).enumerate() {
        if let Some(species) = choice {
            builder = builder.site(Site::new(
                format!("{species}{}", index + 1),
                species,
                *frac,
            )?);
        }
    }
    builder.build()
}

pub(super) fn element_charges(
    structure: &Structure,
    host: &Structure,
    templates: &[DisorderedTemplate],
    sample: Option<&Structure>,
) -> Result<BTreeMap<String, f64>, Error> {
    let mut explicit: BTreeMap<String, f64> = BTreeMap::new();
    for site in structure.sites() {
        if let Some(charge) = site.charge() {
            explicit.entry(site.element().to_owned()).or_insert(charge);
        }
    }
    let mut needed: Vec<String> = host
        .sites()
        .iter()
        .map(|site| site.element().to_owned())
        .collect();
    for template in templates {
        for (element, _) in &template.occupants {
            needed.push(element.clone());
        }
    }
    if !explicit.is_empty() && needed.iter().all(|element| explicit.contains_key(element)) {
        return Ok(explicit);
    }
    let mut charges = BTreeMap::new();
    if let Some(sample) = sample
        && let Ok(report) = oxidation_states(sample, &BvsOptions::default())
    {
        for (element, state) in report.by_element {
            charges.insert(element, f64::from(state));
        }
    }
    Ok(charges)
}
