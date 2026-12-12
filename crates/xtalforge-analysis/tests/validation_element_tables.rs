//! Element scattering tables against cctbx (Task 24.2.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{neutron_scattering_length, xray_form_factor};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn xray_form_factors_match_the_it92_table() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/element_tables.json")).unwrap();
    let tolerance = reference.tolerance("xray_relative").unwrap();
    let mut worst = 0.0_f64;
    let mut compared = 0usize;
    for case in &reference.cases {
        let element = case["element"].as_str().unwrap();
        let s_values = case["s"].as_array().unwrap();
        let expected = case["xray_it92"].as_array().unwrap();
        for (s, expected) in s_values.iter().zip(expected) {
            let s = s.as_f64().unwrap();
            let expected = expected.as_f64().unwrap();
            let actual = xray_form_factor(element, s).unwrap();
            let scale = expected.abs().max(1.0);
            worst = worst.max((actual - expected).abs() / scale);
            compared += 1;
        }
    }
    let _ = record(Measurement::new(
        "elements",
        "98 IT92 elements, 0-2 1/A",
        "L2",
        "cctbx it1992",
        "max_relative_form_factor_error",
        worst,
        tolerance,
    ));
    assert!(compared >= 98 * 21);
    assert!(
        worst <= tolerance,
        "worst relative form-factor error {worst}"
    );
}

#[test]
fn neutron_lengths_match_the_embedded_nist_table() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/element_tables.json")).unwrap();
    let tolerance = reference.tolerance("neutron_absolute_fm").unwrap();
    let mut worst = 0.0_f64;
    let mut compared = 0usize;
    for case in &reference.cases {
        let element = case["element"].as_str().unwrap();
        let Some(expected) = case["embedded_neutron_fm"].as_f64() else {
            assert!(
                neutron_scattering_length(element).is_err(),
                "{element} has no embedded length but the lookup succeeded"
            );
            continue;
        };
        let actual = neutron_scattering_length(element).unwrap() * 1e5;
        worst = worst.max((actual - expected).abs());
        compared += 1;
    }
    let _ = record(Measurement::new(
        "elements",
        "embedded NIST/News 1992 lengths",
        "L2",
        "cctbx neutron_news_1992_table",
        "max_absolute_length_error_fm",
        worst,
        tolerance,
    ));
    assert!(compared >= 70);
    assert!(worst <= tolerance, "worst neutron length error {worst} fm");
}

#[test]
fn element_table_errors_are_reported() {
    assert!(xray_form_factor("Qq", 0.5).is_err());
    assert!(xray_form_factor("Si", -1.0).is_err());
    assert!(xray_form_factor("Si", f64::NAN).is_err());
    assert!(neutron_scattering_length("Qq").is_err());
}
