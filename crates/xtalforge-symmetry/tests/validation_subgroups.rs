//! Maximal subgroups and lowering against cctbx and spglib (Task 24.3.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use xtalforge_core::SymOp;
use xtalforge_io::read_cif;
use xtalforge_symmetry::{
    Subgroup, SymmetryOptions, detect_symmetry, lower_to_subgroup, primitive_operations,
    translationengleiche_subgroups,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn canonical_key(operations: &[SymOp], parent: &[SymOp]) -> Vec<String> {
    let mut best: Option<Vec<String>> = None;
    for operation in parent {
        let inverse = operation.inverse().unwrap();
        let mut triplets = operations
            .iter()
            .map(|candidate| {
                operation
                    .compose(candidate)
                    .unwrap()
                    .compose(&inverse)
                    .unwrap()
                    .triplet()
            })
            .collect::<Vec<_>>();
        triplets.sort();
        if best.as_ref().is_none_or(|current| triplets < *current) {
            best = Some(triplets);
        }
    }
    best.expect("a parent operation")
}

fn maximal(groups: &[Subgroup]) -> Vec<&Subgroup> {
    groups.iter().filter(|group| group.depth == 1).collect()
}

#[test]
fn maximal_translationengleiche_subgroups_match_cctbx() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/subgroups.json")).unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let parent_hall = case["parent_hall_number"].as_u64().unwrap() as u32;
        let parent_number = case["parent_number"].as_u64().unwrap() as u32;
        let parent = primitive_operations(parent_hall).unwrap();
        let groups = translationengleiche_subgroups(parent_hall, 1e-5).unwrap();
        let ours: BTreeMap<Vec<String>, (usize, usize)> = maximal(&groups)
            .into_iter()
            .map(|group| {
                (
                    canonical_key(&group.operations, &parent),
                    (group.index, group.operations.len()),
                )
            })
            .collect();
        let expected: BTreeMap<Vec<String>, (usize, usize)> = case["maximal_translationengleiche"]
            .as_array()
            .unwrap()
            .iter()
            .map(|group| {
                let mut operations = group["operations"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|operation| operation.as_str().unwrap().to_owned())
                    .collect::<Vec<_>>();
                operations.sort();
                (
                    operations,
                    (
                        group["index"].as_u64().unwrap() as usize,
                        group["order"].as_u64().unwrap() as usize,
                    ),
                )
            })
            .collect();
        let differences = ours
            .keys()
            .filter(|key| !expected.contains_key(*key))
            .count()
            + expected
                .keys()
                .filter(|key| !ours.contains_key(*key))
                .count()
            + ours
                .iter()
                .filter(|(key, value)| expected.get(*key).is_some_and(|other| other != *value))
                .count();
        worst = worst.max(differences as f64);
        if differences != 0 {
            failures.push(format!(
                "parent {parent_number} Hall {parent_hall}: {} ours, {} expected",
                ours.len(),
                expected.len()
            ));
        }
    }
    let _ = record(Measurement::new(
        "subgroups",
        "maximal translationengleiche",
        "L2",
        "cctbx 2025.11",
        "subgroup_differences",
        worst,
        0.5,
    ));
    assert!(
        failures.is_empty(),
        "{} subgroup checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(worst <= 0.5, "at least one subgroup set differs");
}

#[test]
fn lowering_to_a_subgroup_returns_the_requested_group() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/lowering.json")).unwrap();
    assert_eq!(reference.cases.len(), 4);
    let mut failures = Vec::new();
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let number = case["number"].as_u64().unwrap() as u32;
        let hall = case["hall_number"].as_u64().unwrap() as u32;
        let text =
            std::fs::read_to_string(repository.join(case["file"].as_str().unwrap())).unwrap();
        let structure = read_cif(&text).unwrap();
        let lowered = lower_to_subgroup(&structure, number, 1e-3)
            .unwrap_or_else(|error| panic!("{name} lower {number}: {error}"));
        let dataset = detect_symmetry(
            &lowered,
            SymmetryOptions {
                symprec: 1e-3,
                ..SymmetryOptions::default()
            },
        )
        .unwrap_or_else(|error| panic!("{name} detect {number}: {error}"));
        if dataset.number != number || dataset.hall_number != hall {
            failures.push(format!(
                "{name}: requested {number}/{hall}, detected {}/{}",
                dataset.number, dataset.hall_number
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{} subgroup lowerings differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
