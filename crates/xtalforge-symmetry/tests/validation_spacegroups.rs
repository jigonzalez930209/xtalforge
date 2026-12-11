//! Space-group catalogue against the spglib Hall database (Task 24.3.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use xtalforge_symmetry::SpaceGroup;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn translation_key(value: f64) -> i64 {
    let wrapped = value.rem_euclid(1.0);
    (wrapped * 1e9).round() as i64 % 1_000_000_000
}

#[test]
fn every_hall_setting_matches_the_spglib_catalogue() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/hall_operations.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    assert_eq!(reference.cases.len(), 530);
    let mut failures = Vec::new();
    for case in &reference.cases {
        let hall = case["hall_number"].as_u64().unwrap() as u32;
        let expected_number = case["number"].as_u64().unwrap() as u32;
        let expected_symbol = case["international"].as_str().unwrap();
        let group = SpaceGroup::from_hall_number(hall).unwrap();
        let mut expected_ops = BTreeSet::new();
        for operation in case["operations"].as_array().unwrap() {
            let rotation = operation["rotation"]
                .as_array()
                .unwrap()
                .iter()
                .map(|value| value.as_i64().unwrap() as i32)
                .collect::<Vec<_>>();
            let translation = operation["translation"]
                .as_array()
                .unwrap()
                .iter()
                .map(|value| translation_key(value.as_f64().unwrap()))
                .collect::<Vec<_>>();
            expected_ops.insert((
                [
                    rotation[0],
                    rotation[1],
                    rotation[2],
                    rotation[3],
                    rotation[4],
                    rotation[5],
                    rotation[6],
                    rotation[7],
                    rotation[8],
                ],
                [translation[0], translation[1], translation[2]],
            ));
        }
        let actual_ops = group
            .operations
            .iter()
            .map(|operation| {
                let r = operation.rotation();
                let t = operation.translation();
                (
                    [
                        r[0][0], r[0][1], r[0][2], r[1][0], r[1][1], r[1][2], r[2][0], r[2][1],
                        r[2][2],
                    ],
                    [
                        translation_key(t[0]),
                        translation_key(t[1]),
                        translation_key(t[2]),
                    ],
                )
            })
            .collect::<BTreeSet<_>>();
        let symbol_match = group.hm_short == expected_symbol
            || group.hm_short.replace(' ', "") == expected_symbol.replace(' ', "");
        let passed = group.number == expected_number
            && group.order() == expected_ops.len()
            && actual_ops == expected_ops
            && symbol_match;
        let _ = record(Measurement::new(
            "spacegroup",
            format!("hall {hall}"),
            "L2",
            "spglib 2.8.0",
            "catalogue_exact",
            if passed { 0.0 } else { 1.0 },
            0.5,
        ));
        if !passed {
            failures.push(format!(
                "Hall {hall}: number {} vs {expected_number}, symbol {:?} vs {expected_symbol:?}, ops {} vs {}",
                group.number,
                group.hm_short,
                actual_ops.len(),
                expected_ops.len()
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{} settings differ:\n{}",
        failures.len(),
        failures
            .iter()
            .take(20)
            .cloned()
            .collect::<Vec<_>>()
            .join("\n")
    );
}
