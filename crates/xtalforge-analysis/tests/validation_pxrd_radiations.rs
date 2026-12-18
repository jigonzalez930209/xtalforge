//! PXRD across radiations against pymatgen (Task 24.5.1).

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

fn radiation(_name: &str, wavelength: f64) -> Radiation {
    // Use the exact pymatgen wavelength so the position comparison isolates
    // the Bragg calculation from small differences in the named constants.
    Radiation::Custom(wavelength)
}

fn peaks(structure: &xtalforge_core::Structure, radiation: Radiation) -> Vec<(f64, f64, usize)> {
    let pattern = calculate_pxrd(
        structure,
        &PxrdOptions {
            radiation,
            two_theta_range: [5.0, 80.0],
            step: 0.02,
            fwhm: 0.1,
        },
    )
    .unwrap();
    let maximum = pattern
        .reflections
        .iter()
        .map(|reflection| reflection.intensity)
        .fold(0.0_f64, f64::max);
    let mut grouped: Vec<(f64, f64, usize)> = Vec::new();
    for reflection in &pattern.reflections {
        let intensity = 100.0 * reflection.intensity / maximum;
        match grouped.last_mut() {
            Some((position, total, multiplicity))
                if (reflection.two_theta - *position).abs() < 1e-6 =>
            {
                *total += intensity;
                *multiplicity += reflection.multiplicity;
            }
            _ => grouped.push((reflection.two_theta, intensity, reflection.multiplicity)),
        }
    }
    let maximum = grouped
        .iter()
        .map(|(_, intensity, _)| *intensity)
        .fold(0.0_f64, f64::max);
    for peak in &mut grouped {
        peak.1 = 100.0 * peak.1 / maximum;
    }
    grouped
}

#[test]
fn pxrd_positions_and_multiplicities_match_pymatgen_across_radiations() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/diffraction/pxrd_radiations.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let position_tolerance = reference.tolerance("position_deg").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_relative").unwrap();
    let mut worst_position = 0.0_f64;
    let mut worst_intensity = 0.0_f64;
    let mut cases = 0usize;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let candidate = peaks(
            &structure,
            radiation(
                case["radiation"].as_str().unwrap(),
                case["wavelength"].as_f64().unwrap(),
            ),
        );
        let expected = case["peaks"].as_array().unwrap();
        let mut used = vec![false; candidate.len()];
        for expected in expected {
            let two_theta = expected["two_theta"].as_f64().unwrap();
            let intensity = expected["intensity"].as_f64().unwrap();
            let multiplicity = expected["multiplicity"].as_u64().unwrap() as usize;
            let Some(index) = candidate
                .iter()
                .enumerate()
                .filter(|(index, _)| !used[*index])
                .min_by(|(_, left), (_, right)| {
                    (left.0 - two_theta)
                        .abs()
                        .partial_cmp(&(right.0 - two_theta).abs())
                        .unwrap()
                })
                .map(|(index, _)| index)
            else {
                continue;
            };
            used[index] = true;
            let peak = &candidate[index];
            let position_error = (peak.0 - two_theta).abs();
            let intensity_error = (peak.1 - intensity).abs();
            worst_position = worst_position.max(position_error);
            worst_intensity = worst_intensity.max(intensity_error);
            assert!(
                position_error <= position_tolerance,
                "{file} {}: position {position_error}",
                case["radiation"]
            );
            assert_eq!(
                peak.2, multiplicity,
                "{file} {}: multiplicity",
                case["radiation"]
            );
            assert!(
                intensity_error <= 100.0 * intensity_tolerance,
                "{file} {}: intensity {intensity_error}",
                case["radiation"]
            );
        }
        cases += 1;
    }
    let _ = record(Measurement::new(
        "pxrd",
        "five materials, six radiations",
        "L2",
        "pymatgen 2026.10.24",
        "max_position_deg",
        worst_position,
        position_tolerance,
    ));
    let _ = record(Measurement::new(
        "pxrd",
        "five materials, six radiations",
        "L2",
        "pymatgen 2026.10.24",
        "max_normalized_intensity_error",
        worst_intensity,
        100.0 * intensity_tolerance,
    ));
    assert!(cases >= 18);
}
