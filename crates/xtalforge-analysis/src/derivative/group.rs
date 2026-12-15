//! Symmetry-group orbit enumeration for one derivative supercell.

#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // bounded site and 3x3 kernels

use std::collections::BTreeMap;

use xtalforge_core::{Error, Structure, SymOp};

use super::hnf::supercell_positions;
use super::parent::{BlockKind, ParentBlock, allocate_counts, build_ordered};
use super::symmetry::{Operation, supercell_operations};
use super::{DerivativeMode, DerivativeOptions, DerivativeStructure, Parent};

#[derive(PartialEq, Eq)]
enum BlockKey {
    Host(String),
    Disorder(Vec<String>),
}

/// Enumerates the symmetry-distinct decorations of one supercell matrix.
pub(super) fn enumerate_supercell(
    parent: &Parent,
    parent_ops: &[SymOp],
    matrix: [[i32; 3]; 3],
    host_supercell: &Structure,
    options: &DerivativeOptions,
    results: &mut Vec<DerivativeStructure>,
    generated: &mut usize,
) -> Result<(), Error> {
    if results.len() >= options.max_structures || *generated >= options.max_candidates {
        return Ok(());
    }
    let lattice = parent
        .lattice
        .transform(matrix.map(|row| row.map(f64::from)))?;
    let mut all_fracs = Vec::new();
    let mut all_blocks = Vec::new();
    let mut dis_indices = Vec::new();
    let mut dis_positions = Vec::new();
    for (block_index, block) in parent.blocks.iter().enumerate() {
        let positions = supercell_positions(block.frac, matrix)?;
        let disorder = matches!(block.kind, BlockKind::Disorder { .. });
        for frac in positions {
            let global = all_fracs.len();
            all_fracs.push(frac);
            all_blocks.push(block_index);
            if disorder {
                dis_indices.push(global);
                dis_positions.push(frac);
            }
        }
    }
    if dis_indices.is_empty() {
        return Ok(());
    }
    let operations = supercell_operations(&lattice, matrix, parent_ops, &all_fracs)?;
    let mut global_to_dis = vec![None; all_fracs.len()];
    for (dis, global) in dis_indices.iter().copied().enumerate() {
        global_to_dis[global] = Some(dis);
    }
    let block_keys: Vec<BlockKey> = parent.blocks.iter().map(block_key).collect();
    let mut group_set: Vec<Vec<u16>> = Vec::new();
    let mut translations: Vec<Vec<u16>> = Vec::new();
    for operation in &operations {
        let Some(block_map) = block_permutation(&operation.perm, &all_blocks, parent.blocks.len())
        else {
            continue;
        };
        if block_map
            .iter()
            .enumerate()
            .any(|(source, target)| block_keys[source] != block_keys[*target])
        {
            continue;
        }
        let Some(inverse) = disorder_inverse(&operation.perm, &dis_indices, &global_to_dis) else {
            continue;
        };
        if is_pure_translation(operation) && !translations.contains(&inverse) {
            translations.push(inverse.clone());
        }
        if !group_set.contains(&inverse) {
            group_set.push(inverse);
        }
    }
    let global_lookup: BTreeMap<&str, usize> = parent
        .global_species
        .iter()
        .enumerate()
        .map(|(id, species)| (species.as_str(), id))
        .collect();
    let mut radices = Vec::with_capacity(dis_indices.len());
    let mut local_to_global = Vec::with_capacity(dis_indices.len());
    for global in &dis_indices {
        let block = &parent.blocks[all_blocks[*global]];
        match &block.kind {
            BlockKind::Disorder { species } => {
                radices.push(species.len());
                let mut mapping = Vec::with_capacity(species.len());
                for name in species {
                    mapping.push(global_lookup.get(name.as_str()).copied().unwrap_or(0));
                }
                local_to_global.push(mapping);
            }
            BlockKind::Host { .. } => return Ok(()),
        }
    }
    let occupancy_target = if options.mode == DerivativeMode::Occupancy {
        let Some(counts) = allocate_counts(&parent.global_fractions, dis_indices.len(), options)
        else {
            return Ok(());
        };
        Some(counts)
    } else {
        None
    };
    let mut name_to_id: BTreeMap<String, u16> = BTreeMap::new();
    for species in &parent.global_species {
        let next = name_to_id.len() as u16;
        name_to_id.entry(species.clone()).or_insert(next);
    }
    for block in &parent.blocks {
        if let BlockKind::Host { element } = &block.kind {
            let next = name_to_id.len() as u16;
            name_to_id.entry(element.clone()).or_insert(next);
        }
    }
    let mut host_species = vec![0_u16; all_fracs.len()];
    let mut all_global_ids: Vec<Vec<u16>> = vec![Vec::new(); parent.blocks.len()];
    for (block_index, block) in parent.blocks.iter().enumerate() {
        match &block.kind {
            BlockKind::Host { element } => {
                let id = name_to_id.get(element).copied().unwrap_or(0);
                for global in 0..all_fracs.len() {
                    if all_blocks[global] == block_index {
                        host_species[global] = id;
                    }
                }
            }
            BlockKind::Disorder { species } => {
                let ids = species
                    .iter()
                    .map(|name| name_to_id.get(name).copied().unwrap_or(0))
                    .collect();
                all_global_ids[block_index] = ids;
            }
        }
    }
    let dis_len = dis_indices.len();
    let species_count = parent.global_species.len();
    let mut colors = vec![0_usize; dis_len];
    let mut observed = vec![0_usize; species_count];
    let mut present = vec![false; species_count];
    let mut scratch = vec![usize::MAX; species_count];
    loop {
        if results.len() >= options.max_structures || *generated >= options.max_candidates {
            break;
        }
        let mut valid = true;
        if let Some(target) = &occupancy_target {
            observed.fill(0);
            for (site, color) in colors.iter().enumerate() {
                let global = local_to_global[site][*color];
                observed[global] += 1;
            }
            valid = &observed == target;
        }
        if valid && options.mode == DerivativeMode::Part {
            present.fill(false);
            for color in &colors {
                if let Some(slot) = present.get_mut(*color) {
                    *slot = true;
                }
            }
            valid = species_count > 0 && present.iter().all(|value| *value);
        }
        if valid {
            *generated += 1;
            let canonical = match options.mode {
                DerivativeMode::Part => {
                    is_canonical_part(&colors, &group_set, species_count, &mut scratch)
                }
                _ => is_canonical_labeled(&colors, &group_set),
            };
            if canonical && !is_superperiodic(&colors, &translations) {
                let decoration: Vec<String> = colors
                    .iter()
                    .enumerate()
                    .map(|(site, color)| {
                        let block = &parent.blocks[all_blocks[dis_indices[site]]];
                        match &block.kind {
                            BlockKind::Disorder { species } => {
                                species.get(*color).cloned().unwrap_or_default()
                            }
                            BlockKind::Host { .. } => String::new(),
                        }
                    })
                    .collect();
                let mut species_at = host_species.clone();
                for (site, color) in colors.iter().enumerate() {
                    let global = dis_indices[site];
                    let block_index = all_blocks[global];
                    species_at[global] = all_global_ids[block_index]
                        .get(*color)
                        .copied()
                        .unwrap_or(0);
                }
                let symmetry_count = operations
                    .iter()
                    .filter(|operation| {
                        (0..species_at.len())
                            .all(|site| species_at[site] == species_at[operation.perm[site]])
                    })
                    .count();
                let ordered = build_ordered(host_supercell, &dis_positions, &decoration)?;
                results.push(DerivativeStructure {
                    supercell: ordered,
                    matrix,
                    decoration,
                    symmetry_count,
                });
                if results.len() >= options.max_structures {
                    break;
                }
            }
        }
        let mut advanced = false;
        for site in (0..dis_len).rev() {
            colors[site] += 1;
            if colors[site] < radices[site] {
                advanced = true;
                break;
            }
            colors[site] = 0;
        }
        if !advanced {
            break;
        }
    }
    Ok(())
}

fn block_key(block: &ParentBlock) -> BlockKey {
    match &block.kind {
        BlockKind::Host { element } => BlockKey::Host(element.clone()),
        BlockKind::Disorder { species } => BlockKey::Disorder(species.clone()),
    }
}

fn block_permutation(perm: &[usize], blocks: &[usize], block_count: usize) -> Option<Vec<usize>> {
    let mut mapping = vec![usize::MAX; block_count];
    for (source, target) in perm.iter().copied().enumerate() {
        let source_block = blocks[source];
        let target_block = blocks[target];
        if mapping[source_block] == usize::MAX {
            mapping[source_block] = target_block;
        } else if mapping[source_block] != target_block {
            return None;
        }
    }
    let mut used = vec![false; block_count];
    for target in &mapping {
        if *target == usize::MAX || used[*target] {
            return None;
        }
        used[*target] = true;
    }
    Some(mapping)
}

fn disorder_inverse(
    perm: &[usize],
    dis_indices: &[usize],
    global_to_dis: &[Option<usize>],
) -> Option<Vec<u16>> {
    let mut inverse = vec![0_u16; dis_indices.len()];
    for (source, global) in dis_indices.iter().copied().enumerate() {
        let target_global = perm[global];
        let target_dis = global_to_dis[target_global]?;
        inverse[target_dis] = source as u16;
    }
    Some(inverse)
}

fn is_pure_translation(operation: &Operation) -> bool {
    operation.rotation == [[1, 0, 0], [0, 1, 0], [0, 0, 1]]
        && operation
            .translation
            .iter()
            .any(|value| (value - value.round()).abs() > 1e-5)
}

fn is_canonical_labeled(colors: &[usize], group: &[Vec<u16>]) -> bool {
    for inverse in group {
        for target in 0..colors.len() {
            let source = usize::from(inverse[target]);
            let value = colors[source];
            if value < colors[target] {
                return false;
            }
            if value > colors[target] {
                break;
            }
        }
    }
    true
}

fn is_canonical_part(
    colors: &[usize],
    group: &[Vec<u16>],
    species_count: usize,
    scratch: &mut [usize],
) -> bool {
    let mut next = 0usize;
    for (index, color) in colors.iter().copied().enumerate() {
        if color > next || color >= species_count {
            return false;
        }
        if color == next {
            next += 1;
        }
        if index + 1 == colors.len() && next != species_count {
            return false;
        }
    }
    if next != species_count {
        return false;
    }
    for inverse in group {
        scratch.fill(usize::MAX);
        let mut mapped_next = 0usize;
        for target in 0..colors.len() {
            let source = usize::from(inverse[target]);
            let original = colors[source];
            let mapped = if scratch[original] == usize::MAX {
                let value = mapped_next;
                scratch[original] = value;
                mapped_next += 1;
                value
            } else {
                scratch[original]
            };
            let current = colors[target];
            if mapped < current {
                return false;
            }
            if mapped > current {
                break;
            }
        }
    }
    true
}

fn is_superperiodic(colors: &[usize], translations: &[Vec<u16>]) -> bool {
    translations.iter().any(|inverse| {
        (0..colors.len()).all(|target| colors[usize::from(inverse[target])] == colors[target])
    })
}
