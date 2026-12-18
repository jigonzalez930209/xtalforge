//! Magnetic form factors against International Tables C 4.4.5 (Task 24.10.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{
    magnetic_form_factor_coefficients, magnetic_form_factor_ion, magnetic_form_factor_j2,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/magnetic_form_factors.json"))
        .unwrap()
}

fn relative(actual: f64, expected: f64) -> f64 {
    if expected == 0.0 {
        actual.abs()
    } else {
        ((actual - expected) / expected).abs()
    }
}

#[test]
fn magnetic_form_factors_match_the_international_tables() {
    let reference = fixture();
    let coefficient_tolerance = reference.tolerance("coefficient_absolute").unwrap();
    let value_tolerance = reference.tolerance("value_relative").unwrap();
    let mut worst_coefficient = 0.0_f64;
    let mut worst_value = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let (j0, j2) = magnetic_form_factor_coefficients(name)
            .unwrap_or_else(|| panic!("{name}: missing coefficients"));
        for (actual, expected) in j0.iter().zip(case["j0"].as_array().unwrap()) {
            let error = (actual - expected.as_f64().unwrap()).abs();
            worst_coefficient = worst_coefficient.max(error);
            assert!(
                error <= coefficient_tolerance,
                "{name}: j0 coefficient {actual} vs {expected}"
            );
        }
        for (actual, expected) in j2.iter().zip(case["j2"].as_array().unwrap()) {
            let error = (actual - expected.as_f64().unwrap()).abs();
            worst_coefficient = worst_coefficient.max(error);
            assert!(
                error <= coefficient_tolerance,
                "{name}: j2 coefficient {actual} vs {expected}"
            );
        }
        let grid = case["grid"].as_array().unwrap();
        for (index, s) in grid.iter().enumerate() {
            let s = s.as_f64().unwrap();
            let actual_j0 = magnetic_form_factor_ion(name, s).unwrap();
            let expected_j0 = case["j0_values"][index].as_f64().unwrap();
            let error = relative(actual_j0, expected_j0);
            worst_value = worst_value.max(error);
            assert!(
                error <= value_tolerance,
                "{name}: j0({s}) {actual_j0} vs {expected_j0}"
            );
            let actual_j2 = magnetic_form_factor_j2(name, s).unwrap();
            let expected_j2 = case["j2_values"][index].as_f64().unwrap();
            let error = if expected_j2 == 0.0 {
                actual_j2.abs()
            } else {
                relative(actual_j2, expected_j2)
            };
            worst_value = worst_value.max(error);
            assert!(
                error <= value_tolerance,
                "{name}: j2({s}) {actual_j2} vs {expected_j2}"
            );
        }
    }
    assert!(magnetic_form_factor_ion("Xx1", 0.1).is_err());
    let _ = record(Measurement::new(
        "magnetic_form_factors",
        "19 ions",
        "L3",
        "International Tables C 4.4.5 via periodictable 2.1.0",
        "max_coefficient_error",
        worst_coefficient,
        coefficient_tolerance,
    ));
    let _ = record(Measurement::new(
        "magnetic_form_factors",
        "19 ions on a sin(theta)/lambda grid",
        "L3",
        "International Tables C 4.4.5 via periodictable 2.1.0",
        "max_relative_value_error",
        worst_value,
        value_tolerance,
    ));
}
