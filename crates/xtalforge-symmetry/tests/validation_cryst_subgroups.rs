//! Maximal subgroup counts and indices against GAP/Cryst (Task 24.3.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_symmetry::{SpaceGroup, klassengleiche_subgroups, translationengleiche_subgroups};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn hnf_transformations(index: u32) -> Vec<[[i32; 3]; 3]> {
    let mut transformations = Vec::new();
    for a in 1..=index {
        if !index.is_multiple_of(a) {
            continue;
        }
        for c in 1..=index / a {
            if !index.is_multiple_of(c) || !index.is_multiple_of(a * c) {
                continue;
            }
            let f = index / (a * c);
            for b in 0..c {
                for d in 0..f {
                    for e in 0..f {
                        transformations.push([
                            [a as i32, 0, 0],
                            [b as i32, c as i32, 0],
                            [d as i32, e as i32, f as i32],
                        ]);
                    }
                }
            }
        }
    }
    transformations
}

#[test]
fn maximal_subgroup_counts_and_indices_match_cryst() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/cryst_subgroups.json"))
            .unwrap();
    assert_eq!(reference.cases.len(), 230);
    let mut translation_failures = Vec::new();
    let mut klassengleiche_failures = Vec::new();
    let mut worst_translation = 0.0_f64;
    let mut worst_klassengleiche = 0.0_f64;
    for case in &reference.cases {
        let number = case["number"].as_u64().unwrap() as u32;
        let group = SpaceGroup::from_number(number).unwrap();
        let hall = group.hall_number;
        let translation = translationengleiche_subgroups(hall, 1e-5).unwrap();
        let mut indices = translation
            .iter()
            .filter(|subgroup| subgroup.depth == 1 && subgroup.index > 1)
            .map(|subgroup| subgroup.index)
            .collect::<Vec<_>>();
        indices.sort_unstable();
        let expected_indices = case["maximal_translationengleiche_indices"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_u64().unwrap() as usize)
            .collect::<Vec<_>>();
        if indices != expected_indices {
            worst_translation = worst_translation.max(1.0);
            translation_failures.push(format!(
                "number {number}: indices {indices:?}, expected {expected_indices:?}"
            ));
        }
        for prime in [2_u32, 3_u32] {
            let expected = case["maximal_klassengleiche_counts"][prime.to_string()]
                .as_u64()
                .unwrap() as usize;
            let mut count = 0;
            for transformation in hnf_transformations(prime) {
                if let Ok(classes) = klassengleiche_subgroups(hall, transformation, 1e-5) {
                    count += classes.len();
                }
            }
            if count != expected {
                worst_klassengleiche = worst_klassengleiche.max(1.0);
                klassengleiche_failures.push(format!(
                    "number {number} index {prime}: {count} classes, expected {expected}"
                ));
            }
        }
    }
    let _ = record(Measurement::new(
        "subgroups",
        "maximal translationengleiche",
        "L2",
        "GAP 4.15.1 / Cryst 4.1.30",
        "index_list_differences",
        worst_translation,
        0.5,
    ));
    let _ = record(Measurement::new(
        "subgroups",
        "maximal klassengleiche",
        "L2",
        "GAP 4.15.1 / Cryst 4.1.30",
        "class_count_differences",
        worst_klassengleiche,
        0.5,
    ));
    assert!(
        translation_failures.is_empty(),
        "{} translationengleiche checks differ:\n{}",
        translation_failures.len(),
        translation_failures.join("\n")
    );
    assert!(
        klassengleiche_failures.is_empty(),
        "{} klassengleiche checks differ:\n{}",
        klassengleiche_failures.len(),
        klassengleiche_failures.join("\n")
    );
}
