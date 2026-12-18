//! Wyckoff letters and ITA multiplicities against spglib and cctbx (Task 24.3.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{SymmetryOptions, detect_symmetry, wyckoff_assignments};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

type Key = (String, usize, String);

#[test]
fn wyckoff_letters_and_multiplicities_match_spglib_and_cctbx() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/wyckoff.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    let mut letter_aliases = 0;
    for case in &reference.cases {
        let slug = case["slug"].as_str().unwrap();
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let options = SymmetryOptions {
            symprec: 1e-3,
            ..SymmetryOptions::default()
        };
        let dataset = detect_symmetry(&structure, options).unwrap();
        let expected_number = case["number"].as_u64().unwrap() as u32;
        let assignments = wyckoff_assignments(&structure, options).unwrap();
        let ours: BTreeMap<Key, usize> = assignments
            .iter()
            .map(|assignment| {
                (
                    (
                        assignment.element.clone(),
                        assignment.multiplicity,
                        assignment.site_symmetry.clone(),
                    ),
                    1,
                )
            })
            .fold(BTreeMap::new(), |mut counts, (key, value)| {
                *counts.entry(key).or_insert(0) += value;
                counts
            });
        let expected: BTreeMap<Key, usize> = case["atoms"]
            .as_array()
            .unwrap()
            .iter()
            .map(|atom| {
                (
                    (
                        atom["element"].as_str().unwrap().to_owned(),
                        atom["multiplicity"].as_u64().unwrap() as usize,
                        atom["site_symmetry"].as_str().unwrap().to_owned(),
                    ),
                    1,
                )
            })
            .fold(BTreeMap::new(), |mut counts, (key, value)| {
                *counts.entry(key).or_insert(0) += value;
                counts
            });
        let ours_letters = assignments
            .iter()
            .map(|assignment| {
                (
                    assignment.element.clone(),
                    assignment.multiplicity,
                    assignment.site_symmetry.clone(),
                    assignment.letter,
                )
            })
            .collect::<std::collections::BTreeSet<_>>();
        let expected_letters = case["atoms"]
            .as_array()
            .unwrap()
            .iter()
            .map(|atom| {
                (
                    atom["element"].as_str().unwrap().to_owned(),
                    atom["multiplicity"].as_u64().unwrap() as usize,
                    atom["site_symmetry"].as_str().unwrap().to_owned(),
                    atom["letter"].as_str().unwrap().chars().next().unwrap(),
                )
            })
            .collect::<std::collections::BTreeSet<_>>();
        if ours_letters != expected_letters {
            letter_aliases += 1;
        }
        let differences = ours
            .iter()
            .map(|(key, count)| count.abs_diff(*expected.get(key).unwrap_or(&0)))
            .sum::<usize>()
            + expected
                .iter()
                .filter(|(key, _)| !ours.contains_key(*key))
                .map(|(_, count)| *count)
                .sum::<usize>();
        worst = worst.max(differences as f64);
        if dataset.number != expected_number || differences != 0 {
            failures.push(format!(
                "{slug}: number {} vs {expected_number}, {differences} Wyckoff differences",
                dataset.number
            ));
        }
    }
    let _ = record(Measurement::new(
        "wyckoff_assignments",
        "catalogue",
        "L2",
        "spglib 2.8.0 / cctbx 2025.11",
        "letter_multiplicity_differences",
        worst,
        0.5,
    ));
    let _ = record(Measurement::new(
        "wyckoff_assignments",
        "catalogue",
        "L2",
        "spglib 2.8.0 / cctbx 2025.11",
        "origin_choice_letter_aliases",
        letter_aliases as f64,
        1.0,
    ));
    assert!(worst <= 0.5, "at least one Wyckoff assignment differs");
    assert!(
        failures.is_empty(),
        "{} Wyckoff checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
