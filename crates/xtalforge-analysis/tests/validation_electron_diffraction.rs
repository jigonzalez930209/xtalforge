//! Electron diffraction spot patterns against pymatgen (Task 24.10.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{SaedOptions, SaedSpot, zone_axis_pattern};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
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
    ReferenceFile::load(repository.join("tests/reference/materials/electron_diffraction.json"))
        .unwrap()
}

fn structure(case: &serde_json::Value) -> Structure {
    let lattice = case["lattice"].as_array().unwrap();
    let matrix = [
        [
            lattice[0][0].as_f64().unwrap(),
            lattice[0][1].as_f64().unwrap(),
            lattice[0][2].as_f64().unwrap(),
        ],
        [
            lattice[1][0].as_f64().unwrap(),
            lattice[1][1].as_f64().unwrap(),
            lattice[1][2].as_f64().unwrap(),
        ],
        [
            lattice[2][0].as_f64().unwrap(),
            lattice[2][1].as_f64().unwrap(),
            lattice[2][2].as_f64().unwrap(),
        ],
    ];
    let mut builder = StructureBuilder::new("electron", Lattice::new(matrix).unwrap());
    for (index, (element, position)) in case["elements"]
        .as_array()
        .unwrap()
        .iter()
        .zip(case["positions"].as_array().unwrap())
        .enumerate()
    {
        builder = builder.site(
            Site::new(
                format!("{}{}", element.as_str().unwrap(), index),
                element.as_str().unwrap(),
                [
                    position[0].as_f64().unwrap(),
                    position[1].as_f64().unwrap(),
                    position[2].as_f64().unwrap(),
                ],
            )
            .unwrap(),
        );
    }
    builder.build().unwrap()
}

fn hkl(spot: &SaedSpot) -> [i32; 3] {
    spot.hkl
}

fn fit_rotation(pairs: &[([f64; 2], [f64; 2])]) -> f64 {
    let mut sxx = 0.0;
    let mut sxy = 0.0;
    let mut syx = 0.0;
    let mut syy = 0.0;
    for (p, q) in pairs {
        sxx += p[0] * q[0];
        sxy += p[0] * q[1];
        syx += p[1] * q[0];
        syy += p[1] * q[1];
    }
    (sxy - syx).atan2(sxx + syy)
}

fn residual(pairs: &[([f64; 2], [f64; 2])], angle: f64, reflect: bool) -> f64 {
    let cosine = angle.cos();
    let sine = angle.sin();
    pairs
        .iter()
        .map(|(p, q)| {
            let y = if reflect { -p[1] } else { p[1] };
            let x = cosine * p[0] - sine * y;
            let y = sine * p[0] + cosine * y;
            ((x - q[0]).powi(2) + (y - q[1]).powi(2)).sqrt()
        })
        .fold(0.0_f64, f64::max)
}

#[test]
fn electron_diffraction_matches_pymatgen() {
    let reference = fixture();
    let reciprocal_tolerance = reference.tolerance("reciprocal_angstrom").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_relative").unwrap();
    println!(
        "Cu f_e(0.5) = {}",
        xtalforge_analysis::electron_scattering_factor("Cu", 0.5).unwrap()
    );
    let mut worst_position = 0.0_f64;
    let mut worst_intensity = 0.0_f64;
    for case in &reference.cases {
        let structure = structure(case);
        let zone_axis = [
            case["zone_axis"][0].as_i64().unwrap() as i32,
            case["zone_axis"][1].as_i64().unwrap() as i32,
            case["zone_axis"][2].as_i64().unwrap() as i32,
        ];
        let options = SaedOptions {
            acceleration_kv: case["voltage_kv"].as_f64().unwrap(),
            zone_axis,
            camera_length_mm: case["camera_length_cm"].as_f64().unwrap() * 10.0,
            field_of_view_mm: case["field_of_view_mm"].as_f64().unwrap(),
            image_size: 256,
            spot_sigma_pixels: 2.0,
            min_intensity: 1e-6,
            central_intensity: 4.0,
            max_laue_index: 0,
        };
        let pattern = zone_axis_pattern(&structure, &options).unwrap();
        let expected = case["spots"].as_array().unwrap();
        let mut pairs = Vec::new();
        let mut actual_intensities = Vec::new();
        let mut expected_intensities = Vec::new();
        for spot in expected {
            let target = [
                spot["hkl"][0].as_i64().unwrap() as i32,
                spot["hkl"][1].as_i64().unwrap() as i32,
                spot["hkl"][2].as_i64().unwrap() as i32,
            ];
            let found = pattern
                .spots
                .iter()
                .find(|spot| hkl(spot) == target)
                .unwrap_or_else(|| panic!("{}: missing hkl {target:?}", case["name"]));
            pairs.push((
                [found.x_mm, found.y_mm],
                [
                    spot["x_mm"].as_f64().unwrap(),
                    spot["y_mm"].as_f64().unwrap(),
                ],
            ));
            actual_intensities.push(found.intensity);
            expected_intensities.push(spot["intensity"].as_f64().unwrap());
        }
        let rotation = fit_rotation(&pairs);
        let rotated = residual(&pairs, rotation, false);
        let reflected_pairs = pairs
            .iter()
            .map(|(p, q)| ([p[0], -p[1]], *q))
            .collect::<Vec<_>>();
        let reflected = residual(&pairs, fit_rotation(&reflected_pairs), true);
        let position_error = rotated.min(reflected);
        let scale = pattern.wavelength * options.camera_length_mm;
        let reciprocal_error = position_error / scale;
        worst_position = worst_position.max(reciprocal_error);
        assert!(
            reciprocal_error <= reciprocal_tolerance,
            "{}: position error {reciprocal_error} 1/A",
            case["name"]
        );
        let actual_max = actual_intensities.iter().copied().fold(0.0_f64, f64::max);
        for (actual, expected) in actual_intensities.iter().zip(&expected_intensities) {
            let error = ((actual / actual_max - expected) / expected.abs().max(1e-9)).abs();
            worst_intensity = worst_intensity.max(error);
            assert!(
                error <= intensity_tolerance,
                "{}: intensity {actual} vs {expected}",
                case["name"]
            );
        }
    }
    let _ = record(Measurement::new(
        "electron_diffraction",
        "Cu 001/011, Si 001/110, NaCl 001",
        "L2",
        "pymatgen 2026.10.24 TEMCalculator",
        "max_reciprocal_error_per_angstrom",
        worst_position,
        reciprocal_tolerance,
    ));
    let _ = record(Measurement::new(
        "electron_diffraction",
        "Cu 001/011, Si 001/110, NaCl 001",
        "L2",
        "pymatgen 2026.10.24 TEMCalculator",
        "max_relative_intensity_error",
        worst_intensity,
        intensity_tolerance,
    ));
}
