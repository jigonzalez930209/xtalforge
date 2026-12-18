//! Calculated PXRD against GSAS-II over the materials catalogue (Task 24.5.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{PxrdOptions, Radiation, calculate_pxrd};
use xtalforge_io::read_cif;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn radiation(name: &str, wavelength: f64) -> Radiation {
    match name {
        "cu-ka" => {
            assert!((Radiation::CuKa.wavelength().unwrap() - wavelength).abs() < 1e-12);
            Radiation::CuKa
        }
        "cu-ka1" => {
            assert!((Radiation::CuKa1.wavelength().unwrap() - wavelength).abs() < 1e-12);
            Radiation::CuKa1
        }
        "mo-ka" => {
            assert!((Radiation::MoKa.wavelength().unwrap() - wavelength).abs() < 1e-12);
            Radiation::MoKa
        }
        "co-ka" => {
            assert!((Radiation::CoKa.wavelength().unwrap() - wavelength).abs() < 1e-12);
            Radiation::CoKa
        }
        "cr-ka" => {
            assert!((Radiation::CrKa.wavelength().unwrap() - wavelength).abs() < 1e-12);
            Radiation::CrKa
        }
        "synchrotron-0.5" => Radiation::Custom(wavelength),
        other => panic!("unknown radiation {other}"),
    }
}

fn grouped_peaks(
    reflections: &[xtalforge_analysis::Reflection],
    threshold: f64,
) -> Vec<(f64, usize, f64)> {
    let mut groups: Vec<(f64, f64, usize)> = Vec::new();
    for reflection in reflections {
        if let Some(last) = groups.last_mut()
            && (reflection.two_theta - last.0).abs() <= 1e-6
        {
            last.1 += reflection.intensity;
            last.2 += reflection.multiplicity;
        } else {
            groups.push((
                reflection.two_theta,
                reflection.intensity,
                reflection.multiplicity,
            ));
        }
    }
    let maximum = groups.iter().map(|group| group.1).fold(0.0_f64, f64::max);
    groups
        .into_iter()
        .filter(|group| maximum > 0.0 && group.1 / maximum >= threshold)
        .map(|(two_theta, intensity, multiplicity)| {
            (two_theta, multiplicity, 100.0 * intensity / maximum)
        })
        .collect()
}

#[test]
fn pxrd_matches_gsas2_over_the_materials_catalogue() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/diffraction/pxrd_gsas.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let position_tolerance = reference.tolerance("position_deg").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_relative").unwrap();
    let threshold = reference
        .tolerance("reflection_threshold_relative")
        .unwrap();
    assert_eq!(reference.cases.len(), 210);
    let mut structures = std::collections::BTreeMap::new();
    let mut worst_position = 0.0_f64;
    let mut worst_intensity = 0.0_f64;
    let mut seen_radiations = std::collections::BTreeSet::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let name = case["radiation"].as_str().unwrap();
        let wavelength = case["wavelength"].as_f64().unwrap();
        seen_radiations.insert(name.to_owned());
        if !structures.contains_key(file) {
            let text = std::fs::read_to_string(repository.join(file)).unwrap();
            structures.insert(file.to_owned(), read_cif(&text).unwrap());
        }
        let structure = structures.get(file).unwrap();
        let pattern = calculate_pxrd(
            structure,
            &PxrdOptions {
                radiation: radiation(name, wavelength),
                two_theta_range: [5.0, 80.0],
                step: 5.0,
                fwhm: 0.1,
            },
        )
        .unwrap();
        let candidate = grouped_peaks(&pattern.reflections, threshold);
        let expected: Vec<(f64, usize, f64)> = case["peaks"]
            .as_array()
            .unwrap()
            .iter()
            .map(|peak| {
                (
                    peak["two_theta"].as_f64().unwrap(),
                    peak["multiplicity"].as_u64().unwrap() as usize,
                    peak["intensity"].as_f64().unwrap(),
                )
            })
            .collect();
        let mut left = 0usize;
        let mut right = 0usize;
        while left < candidate.len() && right < expected.len() {
            let (actual_angle, actual_multiplicity, actual_intensity) = candidate[left];
            let (expected_angle, expected_multiplicity, expected_intensity) = expected[right];
            if (actual_angle - expected_angle).abs() <= position_tolerance {
                let position_error = (actual_angle - expected_angle).abs();
                let intensity_error = (actual_intensity - expected_intensity).abs();
                worst_position = worst_position.max(position_error);
                worst_intensity = worst_intensity.max(intensity_error);
                assert_eq!(
                    actual_multiplicity, expected_multiplicity,
                    "{file} {name}: multiplicity at {expected_angle}"
                );
                assert!(
                    intensity_error <= 100.0 * intensity_tolerance,
                    "{file} {name}: normalized intensity at {expected_angle}: \
                     {actual_intensity} vs {expected_intensity}"
                );
                left += 1;
                right += 1;
            } else if actual_angle < expected_angle {
                panic!(
                    "{file} {name}: unexpected reflection at {actual_angle} \
                     (expected {expected_angle})"
                );
            } else {
                panic!(
                    "{file} {name}: missing reflection at {expected_angle} \
                     (nearest candidate {actual_angle})"
                );
            }
        }
        assert_eq!(
            left,
            candidate.len(),
            "{file} {name}: extra reflections remain"
        );
        assert_eq!(
            right,
            expected.len(),
            "{file} {name}: missing reflections remain"
        );
    }
    assert_eq!(seen_radiations.len(), 6);
    let oracle = format!(
        "GSAS-II {} powder simulation (IT92 form factors, zero anomalous dispersion)",
        reference
            .tool_versions
            .get("gsas2pkg")
            .map_or("unknown", String::as_str)
    );
    let _ = record(Measurement::new(
        "pxrd",
        "35 catalogue materials, six radiations",
        "L2",
        &oracle,
        "max_position_deg",
        worst_position,
        position_tolerance,
    ));
    let _ = record(Measurement::new(
        "pxrd",
        "35 catalogue materials, six radiations",
        "L2",
        &oracle,
        "max_normalized_intensity_error",
        worst_intensity,
        100.0 * intensity_tolerance,
    ));
}
