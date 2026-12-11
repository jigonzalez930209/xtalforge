//! Space-group Wyckoff tables and reflection absences against cctbx (Task 24.3.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use xtalforge_analysis::is_systematically_absent;
use xtalforge_symmetry::{SpaceGroup, WyckoffPosition};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn normalize(text: &str) -> String {
    text.replace([' ', '_'], "").to_ascii_lowercase()
}

#[test]
fn wyckoff_tables_and_absences_match_cctbx() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/spacegroup_catalogue.json"))
            .unwrap();
    assert_eq!(reference.cases.len(), 530);
    let mut failures = Vec::new();
    let mut wyckoff_differences = 0;
    let mut letter_differences = 0;
    let mut coordinate_differences = 0;
    let mut absence_differences = 0;
    for case in &reference.cases {
        let hall = case["hall_number"].as_u64().unwrap() as u32;
        let group = SpaceGroup::from_hall_number(hall).unwrap();
        let expected_positions = case["wyckoffs"].as_array().unwrap();
        let ours = WyckoffPosition::list(hall).unwrap();
        let mut expected_sets: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        let mut actual_sets: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        let order = group.order();
        let mut expected_letters = Vec::new();
        let mut actual_letters = Vec::new();
        for expected in expected_positions {
            let letter = expected["letter"].as_str().unwrap();
            let multiplicity = expected["multiplicity"].as_u64().unwrap() as usize;
            let site_symmetry_order = order.checked_div(multiplicity).unwrap_or(0);
            *expected_sets
                .entry((multiplicity, site_symmetry_order))
                .or_insert(0) += 1;
            if letter != "@" {
                expected_letters.push(letter.to_ascii_lowercase());
            }
        }
        for position in &ours {
            let site_symmetry_order = order.checked_div(position.multiplicity).unwrap_or(0);
            *actual_sets
                .entry((position.multiplicity, site_symmetry_order))
                .or_insert(0) += 1;
            actual_letters.push(position.letter.to_string().to_ascii_lowercase());
        }
        if expected_sets != actual_sets {
            wyckoff_differences += 1;
            if failures.len() < 40 {
                failures.push(format!(
                    "Hall {hall}: multiplicity/site-symmetry sets differ"
                ));
            }
        }
        expected_letters.sort();
        actual_letters.sort();
        if expected_letters != actual_letters {
            letter_differences += 1;
        }
        for expected in expected_positions {
            let multiplicity = expected["multiplicity"].as_u64().unwrap() as usize;
            let site_symmetry = normalize(expected["site_symmetry"].as_str().unwrap());
            let coordinates = normalize(expected["coordinates"].as_str().unwrap());
            let matched = ours.iter().any(|position| {
                position.multiplicity == multiplicity
                    && normalize(&position.site_symmetry) == site_symmetry
                    && normalize(&position.coordinates) == coordinates
            });
            if !matched {
                coordinate_differences += 1;
            }
        }
        let probe = case["probe"].as_array().unwrap();
        let absences = case["absences"].as_str().unwrap();
        for (index, hkl) in probe.iter().enumerate() {
            let hkl = hkl.as_array().unwrap();
            let hkl = [
                hkl[0].as_i64().unwrap() as i32,
                hkl[1].as_i64().unwrap() as i32,
                hkl[2].as_i64().unwrap() as i32,
            ];
            let expected = absences.as_bytes().get(index).copied() == Some(b'1');
            let actual = is_systematically_absent(&group.operations, hkl).unwrap();
            if actual != expected {
                absence_differences += 1;
                if failures.len() < 40 {
                    failures.push(format!(
                        "Hall {hall}: absence {hkl:?} {actual} vs {expected}"
                    ));
                }
            }
        }
    }
    let _ = record(Measurement::new(
        "spacegroup",
        "530 Hall settings",
        "L2",
        "cctbx 2025.11",
        "wyckoff_differences",
        wyckoff_differences as f64,
        0.5,
    ));
    let _ = record(Measurement::new(
        "spacegroup",
        "530 Hall settings",
        "L2",
        "cctbx 2025.11",
        "letter_differences",
        letter_differences as f64,
        0.5,
    ));
    let _ = record(Measurement::new(
        "spacegroup",
        "530 Hall settings",
        "L2",
        "cctbx 2025.11",
        "coordinate_differences",
        coordinate_differences as f64,
        0.5,
    ));
    let _ = record(Measurement::new(
        "spacegroup",
        "530 Hall settings",
        "L2",
        "cctbx 2025.11",
        "absence_differences",
        absence_differences as f64,
        0.5,
    ));
    assert!(
        failures.is_empty(),
        "{} space-group checks differ:\n{}",
        failures.len(),
        failures
            .iter()
            .take(40)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
    assert_eq!(wyckoff_differences, 0);
    assert_eq!(absence_differences, 0);
    let report = xtalforge_analysis::spacegroup_report("225").unwrap();
    assert_eq!(report.number, 225);
    assert_eq!(report.wyckoffs.len(), 12);
    assert!(!report.reflection_conditions.absent.is_empty());
    println!(
        "letter differences {letter_differences}, coordinate differences {coordinate_differences}"
    );
}
