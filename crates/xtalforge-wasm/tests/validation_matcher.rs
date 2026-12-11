//! WASM validation of the matcher and alignment (Task 24.4.1).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use serde_json::Value;
use wasm_bindgen_test::*;
use xtalforge_wasm::{group_structures, kabsch_alignment, match_structures, periodic_rmsd};

const MATCHER_JSON: &str = include_str!("../../../tests/reference/symmetry/matcher.json");
const SI_SOURCE: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const SI_CONVENTIONAL: &str = include_str!("../../../tests/materials/variants/si/conventional.cif");
const NACL: &str = include_str!("../../../tests/materials/nacl.cif");
const ANATASE: &str = include_str!("../../../tests/materials/anatase.cif");
const RUTILE: &str = include_str!("../../../tests/materials/rutile.cif");
const PERIODIC_BASE: &str =
    include_str!("../../../tests/reference/symmetry/matcher/periodic_base.cif");
const PERIODIC_SHIFTED: &str =
    include_str!("../../../tests/reference/symmetry/matcher/periodic_shifted.cif");
const PERIODIC_RATTLED: &str =
    include_str!("../../../tests/reference/symmetry/matcher/periodic_rattled.cif");

fn case() -> Value {
    let document: Value = serde_json::from_str(MATCHER_JSON).expect("matcher fixture");
    document["cases"][0].clone()
}

#[wasm_bindgen_test]
fn match_structures_handles_settings_and_polymorphs() {
    let positive = match_structures(SI_SOURCE, SI_CONVENTIONAL, "cif", "{}").expect("match");
    let positive: Value = serde_json::from_str(&positive).expect("json");
    assert_eq!(positive["matched"], Value::Bool(true));
    assert!(positive["rms"].as_f64().unwrap_or(1.0) < 1e-6);
    let negative = match_structures(ANATASE, RUTILE, "cif", "{}").expect("match");
    let negative: Value = serde_json::from_str(&negative).expect("json");
    assert_eq!(negative["matched"], Value::Bool(false));
}

#[wasm_bindgen_test]
fn group_structures_separates_silicon_from_salt() {
    let texts = vec![
        SI_SOURCE.to_owned(),
        SI_CONVENTIONAL.to_owned(),
        NACL.to_owned(),
    ];
    let grouped = group_structures(texts, "cif", "{}").expect("group");
    let grouped: Value = serde_json::from_str(&grouped).expect("json");
    assert_eq!(grouped["n_structures"], Value::from(3));
    assert_eq!(grouped["n_groups"], Value::from(2));
    assert_eq!(grouped["groups"], serde_json::json!([[0, 1], [2]]));
}

#[wasm_bindgen_test]
fn periodic_rmsd_uses_the_documented_mapping() {
    assert!(
        (periodic_rmsd(PERIODIC_BASE, PERIODIC_SHIFTED, vec![0, 1, 2], "cif").unwrap() - 0.06)
            .abs()
            <= 1e-6
    );
    assert!(
        (periodic_rmsd(PERIODIC_BASE, PERIODIC_RATTLED, vec![0, 1, 2], "cif").unwrap()
            - 0.021_142_374_511_865_743)
            .abs()
            <= 1e-6
    );
}

fn flat(points: &Value) -> Vec<f64> {
    points
        .as_array()
        .expect("points")
        .iter()
        .flat_map(|point| {
            point
                .as_array()
                .expect("xyz")
                .iter()
                .map(|value| value.as_f64().expect("coordinate"))
        })
        .collect()
}

#[wasm_bindgen_test]
fn kabsch_alignment_matches_scipy_and_rdkit_cases() {
    let case = case();
    for name in ["kabsch", "rdkit"] {
        for entry in case[name].as_array().expect("cases") {
            let result = kabsch_alignment(flat(&entry["points"]), flat(&entry["reference"]))
                .expect("alignment");
            let result: Value = serde_json::from_str(&result).expect("json");
            let aligned = result["aligned"].as_array().expect("aligned");
            for (actual, expected) in aligned.iter().zip(entry["aligned"].as_array().unwrap()) {
                for (a, b) in actual
                    .as_array()
                    .unwrap()
                    .iter()
                    .zip(expected.as_array().unwrap())
                {
                    assert!(
                        (a.as_f64().unwrap() - b.as_f64().unwrap()).abs() <= 1e-10,
                        "{name} aligned coordinate mismatch"
                    );
                }
            }
            if name == "kabsch" {
                let error =
                    (result["rmsd"].as_f64().unwrap() - entry["rms"].as_f64().unwrap()).abs();
                assert!(error <= 1e-10, "{name} RMSD mismatch: {error}");
                let translation = result["translation"].as_array().expect("translation");
                for (actual, expected) in translation
                    .iter()
                    .zip(entry["translation"].as_array().unwrap())
                {
                    assert!((actual.as_f64().unwrap() - expected.as_f64().unwrap()).abs() <= 1e-10);
                }
            }
        }
    }
}
