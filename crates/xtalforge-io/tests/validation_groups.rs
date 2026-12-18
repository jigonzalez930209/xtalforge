//! Functional groups against RDKit SMARTS (Task 24.2.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use xtalforge_core::find_groups;
use xtalforge_io::read_xyz;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn functional_groups_match_rdkit_smarts() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/groups.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_xyz(&text).unwrap();
        let ours: BTreeSet<(String, Vec<usize>)> = find_groups(&structure)
            .unwrap()
            .into_iter()
            .map(|group| (group.kind.name().to_owned(), group.atoms))
            .collect();
        let expected: BTreeSet<(String, Vec<usize>)> = case["groups"]
            .as_array()
            .unwrap()
            .iter()
            .map(|group| {
                (
                    group["kind"].as_str().unwrap().to_owned(),
                    group["atoms"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|atom| atom.as_u64().unwrap() as usize)
                        .collect(),
                )
            })
            .collect();
        let difference = ours.symmetric_difference(&expected).count();
        worst = worst.max(difference as f64);
        let _ = record(Measurement::new(
            "groups",
            name,
            "L2",
            "RDKit 2026.9.3 SMARTS",
            "group_atom_set_differences",
            difference as f64,
            0.5,
        ));
        if difference != 0 {
            failures.push(format!(
                "{name}: {difference} group atom sets differ\nours: {ours:?}\nexpected: {expected:?}"
            ));
        }
    }
    assert!(worst <= 0.5, "worst group difference {worst}");
    assert!(
        failures.is_empty(),
        "{} group checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
