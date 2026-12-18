//! Born-charge and polarizability intensities against Phonopy-Spectroscopy
//! (Task 24.10.10).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use serde_json::Value;
use xtalforge_core::Structure;
use xtalforge_ff::vibrations::E2_PER_AMU_TO_KM_PER_MOL;
use xtalforge_ff::{
    BornCharges, IrOptions, RamanOptions, RamanTensorSet, VibrationalModes, ir_spectrum_with_born,
    raman_spectrum,
};
use xtalforge_testkit::ReferenceFile;

const RAMAN_SCALE: f64 = 45.0;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn matrix3(value: &Value) -> [[f64; 3]; 3] {
    let rows = value.as_array().expect("matrix rows");
    assert_eq!(rows.len(), 3);
    let mut output = [[0.0; 3]; 3];
    for (row, values) in rows.iter().enumerate() {
        let columns = values.as_array().expect("matrix columns");
        assert_eq!(columns.len(), 3);
        for (column, value) in columns.iter().enumerate() {
            output[row][column] = value.as_f64().expect("matrix entry");
        }
    }
    output
}

fn vector3(value: &Value) -> [f64; 3] {
    let values = value.as_array().expect("vector");
    assert_eq!(values.len(), 3);
    [
        values[0].as_f64().unwrap(),
        values[1].as_f64().unwrap(),
        values[2].as_f64().unwrap(),
    ]
}

fn molecule(elements: &[String]) -> Structure {
    let mut points = Vec::new();
    for (index, element) in elements.iter().enumerate() {
        let offset = index as f64;
        points.push((element.clone(), [offset, offset * 0.5, 0.0]));
    }
    Structure::molecule("reference", &points, 8.0).expect("molecule")
}

fn relative_close(actual: f64, expected: f64, tolerance: f64) -> bool {
    let scale = actual.abs().max(expected.abs()).max(1e-12);
    (actual - expected).abs() <= tolerance * scale
}

#[test]
fn born_and_raman_intensities_match_phonopy_spectroscopy() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/phonopy_spectroscopy.json"))
            .expect("fixture");
    reference.verify_inputs(&repository).expect("input digests");
    let tolerance = reference.tolerance("relative").expect("relative tolerance");
    assert_eq!(reference.cases.len(), 3);
    let mut ir_cases = 0usize;
    let mut raman_cases = 0usize;
    for case in &reference.cases {
        let kind = case["kind"].as_str().expect("kind");
        if kind == "ir-born" {
            let elements: Vec<String> = case["elements"]
                .as_array()
                .expect("elements")
                .iter()
                .map(|value| value.as_str().unwrap().to_owned())
                .collect();
            let structure = molecule(&elements);
            let mode_count = case["mode_count"].as_u64().unwrap() as usize;
            let mut frequencies = vec![0.0; mode_count];
            let mut modes = vec![vec![[0.0; 3]; elements.len()]; mode_count];
            let recorded = case["modes"].as_array().expect("modes");
            for (entry, record) in recorded.iter().enumerate() {
                let index = record["mode"].as_u64().unwrap() as usize;
                frequencies[index] = record["frequency"].as_f64().unwrap();
                let displacement: Vec<[f64; 3]> = record["displacement"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(vector3)
                    .collect();
                assert_eq!(displacement.len(), elements.len());
                modes[index] = displacement;
                assert_eq!(entry, index.saturating_sub(mode_count - recorded.len()));
            }
            let zero_modes: Vec<usize> = frequencies
                .iter()
                .enumerate()
                .filter_map(|(index, frequency)| (*frequency == 0.0).then_some(index))
                .collect();
            let vibrational = VibrationalModes {
                frequencies,
                modes,
                zero_modes,
                imaginary: Vec::new(),
            };
            let born = BornCharges::from_tensors(
                case["born_tensors"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(matrix3)
                    .collect(),
            );
            let spectrum =
                ir_spectrum_with_born(&structure, &vibrational, &born, &IrOptions::default())
                    .expect("IR spectrum");
            assert_eq!(spectrum.peaks.len(), recorded.len());
            for record in recorded {
                let frequency = record["frequency"].as_f64().unwrap();
                let expected = record["phonopy_intensity_e2_amu"].as_f64().unwrap();
                let peak = spectrum
                    .peaks
                    .iter()
                    .find(|peak| (peak.frequency - frequency).abs() < 1e-9)
                    .expect("peak frequency");
                let raw = peak.intensity / E2_PER_AMU_TO_KM_PER_MOL;
                assert!(
                    relative_close(raw, expected, tolerance),
                    "{} mode {}: {} != {}",
                    case["name"],
                    record["mode"],
                    raw,
                    expected
                );
            }
            ir_cases += 1;
        } else if kind == "raman" {
            let recorded = case["modes"].as_array().expect("Raman modes");
            let frequencies: Vec<f64> = recorded
                .iter()
                .map(|record| record["frequency"].as_f64().unwrap())
                .collect();
            let tensors: Vec<[[f64; 3]; 3]> = recorded
                .iter()
                .map(|record| matrix3(&record["phonopy_tensor"]))
                .collect();
            let modes = VibrationalModes {
                frequencies: frequencies.clone(),
                modes: frequencies.iter().map(|_| vec![[1.0, 0.0, 0.0]]).collect(),
                zero_modes: Vec::new(),
                imaginary: Vec::new(),
            };
            let tensor_set = RamanTensorSet::from_tensors(tensors);
            let spectrum =
                raman_spectrum(&modes, &tensor_set, &RamanOptions::default()).expect("Raman");
            assert_eq!(spectrum.peaks.len(), recorded.len());
            for record in recorded {
                let frequency = record["frequency"].as_f64().unwrap();
                let expected = record["phonopy_scalar_activity"].as_f64().unwrap() / RAMAN_SCALE;
                let peak = spectrum
                    .peaks
                    .iter()
                    .find(|peak| (peak.frequency - frequency).abs() < 1e-9)
                    .expect("Raman peak");
                assert!(
                    relative_close(peak.activity, expected, tolerance),
                    "{} at {}: {} != {}",
                    case["name"],
                    frequency,
                    peak.activity,
                    expected
                );
            }
            raman_cases += 1;
        } else {
            panic!("unknown case kind {kind}");
        }
    }
    assert_eq!(ir_cases, 2);
    assert_eq!(raman_cases, 1);
}
