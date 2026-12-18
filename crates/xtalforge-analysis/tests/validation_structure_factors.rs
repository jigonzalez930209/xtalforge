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
    let export_absolute_tolerance = reference.tolerance("hkl_intensity_absolute").unwrap();
    let mut worst_amplitude = 0.0_f64;
    let mut worst_phase = 0.0_f64;
    let mut worst_export_absolute = 0.0_f64;
    let mut worst_export_relative = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let wavelength = case["wavelength"].as_f64().unwrap();
        let options = StructureFactorOptions {
            radiation: RadiationSource::xray(wavelength).unwrap(),
            two_theta_range: [5.0, 80.0],
            min_amplitude: 0.0,
        };
        let factors = structure_factors(&structure, &options).unwrap();
        let expanded = structure.as_p1().unwrap();
        let expanded_factors = structure_factors(&expanded, &options).unwrap();
        assert_eq!(expanded_factors.len(), factors.len(), "{file}: as_p1 count");
        let expanded_by_hkl: BTreeMap<[i32; 3], &StructureFactor> = expanded_factors
            .iter()
            .map(|factor| (factor.hkl, factor))
            .collect();
        for factor in &factors {
            let expanded_factor = expanded_by_hkl
                .get(&factor.hkl)
                .unwrap_or_else(|| panic!("{file}: as_p1 missing {:?}", factor.hkl));
            let amplitude_error =
                relative(expanded_factor.amplitude_squared, factor.amplitude_squared);
            assert!(
                amplitude_error <= 1e-9,
                "{file} {:?}: as_p1 amplitude error {amplitude_error}",
                factor.hkl
            );
        }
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
        let mut lines = exported.lines();
        let mut exported_count = 0usize;
        for factor in &factors {
            let line = lines.next().unwrap();
            assert_eq!(line.len(), 28, "{file}: HKLF4 fixed-width record {line:?}");
            let hkl = [
                line[0..4].trim().parse::<i32>().unwrap(),
                line[4..8].trim().parse::<i32>().unwrap(),
                line[8..12].trim().parse::<i32>().unwrap(),
            ];
            assert_eq!(hkl, factor.hkl, "{file}: HKL index order");
            let expected = case["reflections"]
                .as_array()
                .unwrap()
                .iter()
                .find(|item| {
                    item["hkl"][0].as_i64().unwrap() == i64::from(hkl[0])
                        && item["hkl"][1].as_i64().unwrap() == i64::from(hkl[1])
                        && item["hkl"][2].as_i64().unwrap() == i64::from(hkl[2])
                })
                .unwrap_or_else(|| panic!("{file}: no reference for {hkl:?}"));
            let exported_intensity = line[12..20].trim().parse::<f64>().unwrap();
            let expected_intensity = expected["amplitude_squared"].as_f64().unwrap();
            let absolute_error = (exported_intensity - expected_intensity).abs();
            worst_export_absolute = worst_export_absolute.max(absolute_error);
            assert!(
                absolute_error <= export_absolute_tolerance,
                "{file} {hkl:?}: HKL intensity absolute error {absolute_error}"
            );
            if expected_intensity >= 50.0 {
                let relative_error = relative(exported_intensity, expected_intensity);
                worst_export_relative = worst_export_relative.max(relative_error);
                assert!(
                    relative_error <= intensity_tolerance,
                    "{file} {hkl:?}: HKL intensity relative error {relative_error}"
                );
            }
            exported_count += 1;
        }
        assert_eq!(exported_count, factors.len());
        assert_eq!(lines.next(), Some("   0   0   0    0.00    0.00"));
    }
    let _ = record(Measurement::new(
        "structure_factors",
        "six catalogue materials",
        "L2",
        "cctbx 2025.11",
        "max_relative_amplitude_error",
        worst_amplitude,
        amplitude_tolerance,
    ));
    let _ = record(Measurement::new(
        "structure_factors",
        "six catalogue materials",
        "L2",
        "cctbx 2025.11",
        "max_phase_error_deg",
        worst_phase,
        phase_tolerance,
    ));
    let _ = record(Measurement::new(
        "structure_factors",
        "six catalogue materials",
        "L0",
        "HKLF4 fixed-column export",
        "max_absolute_intensity_error",
        worst_export_absolute,
        export_absolute_tolerance,
    ));
    let _ = record(Measurement::new(
        "structure_factors",
        "six catalogue materials, I >= 50",
        "L0",
        "HKLF4 fixed-column export",
        "max_relative_intensity_error",
        worst_export_relative,
        intensity_tolerance,
    ));
    assert!(
        worst_export_absolute <= export_absolute_tolerance,
        "HKL export absolute {worst_export_absolute}"
    );
    assert!(
        worst_export_relative <= intensity_tolerance,
        "HKL export relative {worst_export_relative}"
    );
}
