//! Measured-source licensing manifest and NIST SRM certified line positions
//! (Task 24.1.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{PxrdOptions, Radiation, calculate_pxrd};
use xtalforge_core::{Lattice, Site, StructureBuilder};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn non_empty(case: &serde_json::Value, key: &str) -> String {
    let value = case[key]
        .as_str()
        .unwrap_or_else(|| panic!("missing string field {key} in {case}"));
    assert!(!value.trim().is_empty(), "empty field {key}");
    value.to_owned()
}

#[test]
fn measured_sources_record_every_licence_and_on_demand_access() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/measured_sources.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let required = [
        "nist_srm_certificates",
        "cpd_pbso4_round_robin",
        "rruff_minerals",
        "gsas2_tutorial_data",
        "nist_isodb_isotherms",
        "iza_framework_data",
        "magndata",
    ];
    assert_eq!(reference.cases.len(), required.len());
    let mut seen = 0usize;
    for case in &reference.cases {
        let id = non_empty(case, "id");
        let _ = non_empty(case, "title");
        let _ = non_empty(case, "licence");
        let _ = non_empty(case, "url");
        let _ = non_empty(case, "citation");
        let _ = non_empty(case, "notes");
        assert!(
            case["redistributable"].is_boolean(),
            "{id}: redistributable must be boolean"
        );
        assert!(case["on_demand"].is_boolean(), "{id}: on_demand");
        assert!(case["bundled"].is_boolean(), "{id}: bundled");
        let red = case["redistributable"].as_bool().unwrap();
        let bundled = case["bundled"].as_bool().unwrap();
        if !red && !bundled {
            assert_eq!(
                case["on_demand"].as_bool(),
                Some(true),
                "{id}: non-redistributable source must be downloadable on demand"
            );
        }
        assert!(
            case["download_urls"].is_array(),
            "{id}: download_urls must be an array"
        );
        if id == "magndata" {
            assert!(bundled, "the 46-entry MAGNDATA subset is committed");
        }
        if id == "nist_srm_certificates" {
            assert!(
                case["download_urls"]
                    .as_array()
                    .is_some_and(|urls| urls.len() == 3),
                "three SRM certificate URLs"
            );
        }
        assert!(required.contains(&id.as_str()), "unexpected source {id}");
        seen += 1;
    }
    assert_eq!(seen, required.len());
}

#[test]
fn srm_certified_cells_reproduce_the_certificate_line_positions() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/srm_certificates.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("two_theta_degrees").unwrap();
    assert_eq!(reference.cases.len(), 3);
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let id = non_empty(case, "id");
        let material = non_empty(case, "material");
        let certificate_url = non_empty(case, "certificate_url");
        let _ = non_empty(case, "note");
        assert!(
            certificate_url.starts_with("https://tsapps.nist.gov/srmext/certificates/"),
            "{id}: certificate URL"
        );
        let cell = case["cell"].as_array().unwrap();
        let value = |index: usize| cell[index].as_f64().unwrap();
        let lattice =
            Lattice::from_parameters(value(0), value(1), value(2), value(3), value(4), value(5))
                .unwrap();
        let structure = StructureBuilder::new(id.clone(), lattice)
            .site(Site::new("C1", "C", [0.0, 0.0, 0.0]).unwrap())
            .build()
            .unwrap();
        let wavelength = case["wavelength_A"].as_f64().unwrap();
        let pattern = calculate_pxrd(
            &structure,
            &PxrdOptions {
                radiation: Radiation::Custom(wavelength),
                two_theta_range: [5.0, 90.0],
                step: 0.02,
                fwhm: 0.1,
            },
        )
        .unwrap();
        assert!(!pattern.reflections.is_empty(), "{id}: no reflections");
        let mut case_worst = 0.0_f64;
        for reflection in &pattern.reflections {
            let hkl = reflection.hkl.map(f64::from);
            let spacing = lattice.d_spacing(hkl).unwrap();
            let sine = wavelength / (2.0 * spacing);
            if !(0.0..=1.0).contains(&sine) {
                continue;
            }
            let expected = 2.0 * sine.asin().to_degrees();
            let error = (reflection.two_theta - expected).abs();
            case_worst = case_worst.max(error);
        }
        worst = worst.max(case_worst);
        assert!(
            case_worst <= tolerance,
            "{id} ({material}): line position error {case_worst:.3e} > {tolerance:.3e}"
        );
    }
    let _ = record(Measurement::new(
        "pxrd",
        "NIST SRM 640f Si, 660c LaB6 and 676a Al2O3 certified cells, Cu Ka1",
        "L3",
        "NIST SRM certificate lattice parameters and Bragg law",
        "max_two_theta_error_degrees",
        worst,
        tolerance,
    ));
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    assert!(!values.is_empty(), "median of no values");
    let middle = values.len() / 2;
    if values.len().is_multiple_of(2) {
        0.5 * (values[middle - 1] + values[middle])
    } else {
        values[middle]
    }
}

#[test]
fn srm_measured_patterns_match_certified_cells_after_zero_shift() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/srm_patterns.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let position_tolerance = reference.tolerance("measured_position_deg").unwrap();
    let zero_bound = reference.tolerance("zero_shift_bound_deg").unwrap();
    assert_eq!(reference.cases.len(), 2);
    for case in &reference.cases {
        let id = non_empty(case, "id");
        let archive = non_empty(case, "archive");
        assert!(
            archive.starts_with("https://data.nist.gov/"),
            "{id}: archive URL"
        );
        assert_eq!(non_empty(case, "archive_sha256").len(), 64);
        let cell = case["cell"].as_array().unwrap();
        let value = |index: usize| cell[index].as_f64().unwrap();
        let lattice =
            Lattice::from_parameters(value(0), value(1), value(2), value(3), value(4), value(5))
                .unwrap();
        let structure = StructureBuilder::new(id.clone(), lattice)
            .site(Site::new("C1", "C", [0.0, 0.0, 0.0]).unwrap())
            .build()
            .unwrap();
        let wavelength = case["wavelength_A"].as_f64().unwrap();
        let pattern = calculate_pxrd(
            &structure,
            &PxrdOptions {
                radiation: Radiation::Custom(wavelength),
                two_theta_range: [5.0, 160.0],
                step: 10.0,
                fwhm: 0.1,
            },
        )
        .unwrap();
        let patterns = case["patterns"].as_array().unwrap();
        assert_eq!(patterns.len(), 20, "{id}: 20 measured patterns");
        let mut worst = 0.0_f64;
        for measured in patterns {
            let file = measured["file"].as_str().unwrap();
            let peaks = measured["peaks"].as_array().unwrap();
            assert!(peaks.len() >= 11, "{file}: too few extracted peaks");
            let mut differences = Vec::with_capacity(peaks.len());
            for peak in peaks {
                let hkl = peak["hkl"].as_array().unwrap();
                let hkl = [
                    hkl[0].as_i64().unwrap() as i32,
                    hkl[1].as_i64().unwrap() as i32,
                    hkl[2].as_i64().unwrap() as i32,
                ];
                let calculated = pattern
                    .reflections
                    .iter()
                    .find(|reflection| reflection.hkl == hkl)
                    .unwrap_or_else(|| panic!("{id} {file}: no reflection {hkl:?}"))
                    .two_theta;
                let observed = peak["observed_two_theta"].as_f64().unwrap();
                differences.push(observed - calculated);
            }
            let zero_shift = median(differences.clone());
            assert!(
                zero_shift.abs() <= zero_bound,
                "{id} {file}: zero shift {zero_shift:.4} exceeds {zero_bound}"
            );
            for difference in differences {
                worst = worst.max((difference - zero_shift).abs());
            }
        }
        assert!(
            worst <= position_tolerance,
            "{id}: measured line residual {worst:.4} > {position_tolerance}"
        );
        let _ = record(Measurement::new(
            "pxrd",
            format!("{id} 20 measured patterns, zero shift removed"),
            "L3",
            "NIST SRM archived measured patterns and certified cell",
            "max_position_error_deg",
            worst,
            position_tolerance,
        ));
    }
}
