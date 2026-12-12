//! Single-crystal structure factors against cctbx (Task 24.5.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_analysis::{
    RadiationSource, StructureFactor, StructureFactorOptions, hkl_text, structure_factors,
};
use xtalforge_io::read_cif;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn relative(actual: f64, expected: f64) -> f64 {
    if expected == 0.0 {
        actual.abs()
    } else {
        ((actual - expected) / expected).abs()
    }
}

fn phase_degrees(real: f64, imaginary: f64) -> f64 {
    imaginary.atan2(real).to_degrees()
}

fn wrapped_degrees(difference: f64) -> f64 {
    let mut value = difference % 360.0;
    if value > 180.0 {
        value -= 360.0;
    }
    if value < -180.0 {
        value += 360.0;
    }
    value.abs()
}

#[test]
fn structure_factors_match_cctbx_and_the_hkl_export() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/diffraction/structure_factors.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let amplitude_tolerance = reference.tolerance("amplitude_relative").unwrap();
    let phase_tolerance = reference.tolerance("phase_deg").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_relative").unwrap();
    let mut worst_amplitude = 0.0_f64;
    let mut worst_phase = 0.0_f64;
    let mut worst_export = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let wavelength = case["wavelength"].as_f64().unwrap();
        let factors = structure_factors(
            &structure,
            &StructureFactorOptions {
                radiation: RadiationSource::xray(wavelength).unwrap(),
                two_theta_range: [5.0, 80.0],
                min_amplitude: 0.0,
            },
        )
        .unwrap();
        let by_hkl: BTreeMap<[i32; 3], &StructureFactor> =
            factors.iter().map(|factor| (factor.hkl, factor)).collect();
        for expected in case["reflections"].as_array().unwrap() {
            let hkl = [
                expected["hkl"][0].as_i64().unwrap() as i32,
                expected["hkl"][1].as_i64().unwrap() as i32,
                expected["hkl"][2].as_i64().unwrap() as i32,
            ];
            let Some(factor) = by_hkl.get(&hkl) else {
                panic!("{file}: missing reflection {hkl:?}");
            };
            let expected_amplitude = expected["amplitude_squared"].as_f64().unwrap();
            let expected_real = expected["real"].as_f64().unwrap();
            let expected_imaginary = expected["imaginary"].as_f64().unwrap();
            let amplitude_error = relative(factor.amplitude_squared, expected_amplitude);
            let phase_error = wrapped_degrees(
                phase_degrees(factor.real, factor.imaginary)
                    - phase_degrees(expected_real, expected_imaginary),
            );
            worst_amplitude = worst_amplitude.max(amplitude_error);
            worst_phase = worst_phase.max(phase_error);
            assert!(
                amplitude_error <= amplitude_tolerance,
                "{file} {hkl:?}: amplitude error {amplitude_error}"
            );
            assert!(
                phase_error <= phase_tolerance,
                "{file} {hkl:?}: phase error {phase_error}"
            );
        }
        let exported = hkl_text(&factors);
        for line in exported.lines() {
            let columns = line.split_whitespace().collect::<Vec<_>>();
            assert_eq!(columns.len(), 5, "{file}: HKL columns");
            let hkl = [
                columns[0].parse::<i32>().unwrap(),
                columns[1].parse::<i32>().unwrap(),
                columns[2].parse::<i32>().unwrap(),
            ];
            let expected = case["reflections"].as_array().unwrap().iter().find(|item| {
                item["hkl"][0].as_i64().unwrap() == i64::from(hkl[0])
                    && item["hkl"][1].as_i64().unwrap() == i64::from(hkl[1])
                    && item["hkl"][2].as_i64().unwrap() == i64::from(hkl[2])
            });
            if let Some(expected) = expected {
                let exported_intensity = columns[3].parse::<f64>().unwrap();
                let expected_intensity = expected["amplitude_squared"].as_f64().unwrap();
                worst_export = worst_export.max(relative(exported_intensity, expected_intensity));
            }
        }
    }
    let _ = record(Measurement::new(
        "structure_factors",
        "five corpus materials",
        "L2",
        "cctbx 2025.11",
        "max_relative_amplitude_error",
        worst_amplitude,
        amplitude_tolerance,
    ));
    let _ = record(Measurement::new(
        "structure_factors",
        "five corpus materials",
        "L2",
        "cctbx 2025.11",
        "max_phase_error_deg",
        worst_phase,
        phase_tolerance,
    ));
    let _ = record(Measurement::new(
        "structure_factors",
        "five corpus materials",
        "L0",
        "HKL export round trip",
        "max_relative_intensity_error",
        worst_export,
        intensity_tolerance,
    ));
    assert!(
        worst_export <= intensity_tolerance,
        "HKL export {worst_export}"
    );
}
