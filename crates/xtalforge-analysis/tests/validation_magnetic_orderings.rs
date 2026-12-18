//! Magnetic ordering enumeration against pymatgen MagneticStructureEnumerator
//! (Task 24.10.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use serde_json::Value;
use xtalforge_analysis::{MagneticOrderingKind, MagneticOrderingOptions, magnetic_orderings};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn structure_from_case(case: &Value) -> Structure {
    let matrix = case["lattice"].as_array().unwrap();
    let mut rows = [[0.0_f64; 3]; 3];
    for (row, values) in matrix.iter().enumerate() {
        for (column, value) in values.as_array().unwrap().iter().enumerate() {
            rows[row][column] = value.as_f64().unwrap();
        }
    }
    let mut builder =
        StructureBuilder::new(case["name"].as_str().unwrap(), Lattice::new(rows).unwrap());
    for (index, site) in case["sites"].as_array().unwrap().iter().enumerate() {
        let frac = site["frac"].as_array().unwrap();
        let position = [
            frac[0].as_f64().unwrap(),
            frac[1].as_f64().unwrap(),
            frac[2].as_f64().unwrap(),
        ];
        let element = site["element"].as_str().unwrap();
        builder = builder.site(
            Site::new(format!("{element}{index}"), element, position)
                .unwrap()
                .with_prop("magmom", site["magmom"].clone()),
        );
    }
    builder.build().unwrap()
}

fn normalise(mut moments: Vec<f64>) -> Vec<f64> {
    if let Some(value) = moments.iter().copied().find(|value| value.abs() > 1e-12)
        && value < 0.0
    {
        for moment in &mut moments {
            *moment = -*moment;
        }
    }
    moments
}

#[test]
fn magnetic_orderings_match_pymatgen_enumerator() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/magnetic_orderings.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let count_tolerance = reference.tolerance("count_exact").unwrap();
    let moment_tolerance = reference.tolerance("moment_absolute").unwrap();
    let source: Value = serde_json::from_str(
        &std::fs::read_to_string(repository.join("tests/materials/magnetic_orderings.json"))
            .unwrap(),
    )
    .unwrap();
    let inputs = source["cases"].as_array().unwrap();
    let mut count_mismatches = 0usize;
    let mut worst_moment = 0.0_f64;
    let mut compared = 0usize;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let source_case = inputs
            .iter()
            .find(|candidate| candidate["name"] == name)
            .expect("input case");
        let structure = structure_from_case(source_case);
        let orderings =
            magnetic_orderings(&structure, &MagneticOrderingOptions::default()).unwrap();
        let expected_count = case["n_orderings"].as_u64().unwrap() as usize;
        if orderings.len() != expected_count {
            count_mismatches += 1;
        }
        assert_eq!(orderings.len(), expected_count, "{name}: ordering count");
        let mut actual: Vec<Vec<f64>> = orderings
            .iter()
            .map(|ordering| normalise(ordering.moments.clone()))
            .collect();
        actual.sort_by(|left, right| {
            for (a, b) in left.iter().zip(right) {
                let order = a.total_cmp(b);
                if order != std::cmp::Ordering::Equal {
                    return order;
                }
            }
            left.len().cmp(&right.len())
        });
        let expected = case["configurations"].as_array().unwrap();
        assert_eq!(actual.len(), expected.len(), "{name}: configurations");
        for (actual_moments, expected_moments) in actual.iter().zip(expected) {
            let expected_values: Vec<f64> = expected_moments
                .as_array()
                .unwrap()
                .iter()
                .map(|value| value.as_f64().unwrap())
                .collect();
            assert_eq!(actual_moments.len(), expected_values.len(), "{name}: sites");
            for (actual_value, expected_value) in actual_moments.iter().zip(&expected_values) {
                let error = (actual_value - expected_value).abs();
                worst_moment = worst_moment.max(error);
                assert!(
                    error <= moment_tolerance,
                    "{name}: {actual_value} vs {expected_value} ({error})"
                );
            }
            let all_positive = actual_moments.iter().all(|value| *value >= 0.0);
            let matching = orderings.iter().find(|ordering| {
                normalise(ordering.moments.clone())
                    .iter()
                    .zip(actual_moments)
                    .all(|(left, right)| (left - right).abs() <= moment_tolerance)
            });
            if let Some(ordering) = matching {
                let expected_kind = if all_positive {
                    MagneticOrderingKind::Ferromagnetic
                } else {
                    MagneticOrderingKind::Antiferromagnetic
                };
                assert_eq!(ordering.kind, expected_kind, "{name}: ordering kind");
            }
        }
        compared += 1;
    }
    assert!(compared >= 3);
    for (metric, measured, tolerance) in [
        ("count_mismatches", count_mismatches as f64, count_tolerance),
        ("moment_absolute", worst_moment, moment_tolerance),
    ] {
        let recorded = record(Measurement::new(
            "magnetic_orderings",
            "hcp Fe, rutile MnO2 and P1 two-ion cells",
            "L2",
            "pymatgen 2026.10.24 MagneticStructureEnumerator",
            metric,
            measured,
            tolerance,
        ));
        assert!(
            recorded.passed,
            "{} = {} exceeds {}",
            recorded.metric, recorded.measured, recorded.tolerance
        );
    }
}
