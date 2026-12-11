//! WASM validation of bond valence and oxidation states (Task 24.4.3).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use serde_json::Value;
use wasm_bindgen_test::*;
use xtalforge_wasm::{bond_valence_sums, oxidation_states};

const MAGNETITE: &str = include_str!("../../../tests/materials/fe3o4.cif");

#[wasm_bindgen_test]
fn magnetite_has_site_resolved_iron() {
    let text = oxidation_states(MAGNETITE, "cif", 5.0).expect("oxidation");
    let report: Value = serde_json::from_str(&text).expect("json");
    let mut ferrous = 0;
    let mut ferric = 0;
    for site in report["sites"].as_array().unwrap() {
        if site["element"] == "Fe" {
            match site["state"].as_i64() {
                Some(2) => ferrous += 1,
                Some(3) => ferric += 1,
                _ => panic!("unexpected iron state"),
            }
        }
    }
    assert_eq!(ferrous, 8);
    assert_eq!(ferric, 16);
    let average = report["average_by_element"]["Fe"].as_f64().unwrap();
    assert!((average - 8.0 / 3.0).abs() <= 1e-3);
    assert_eq!(report["neutral"], Value::Bool(true));
}

#[wasm_bindgen_test]
fn bond_valence_sums_cover_every_site() {
    let text = bond_valence_sums(MAGNETITE, "cif", 5.0).expect("bvs");
    let report: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(report["sites"].as_array().map(Vec::len), Some(56));
    assert!(
        report["sites"]
            .as_array()
            .unwrap()
            .iter()
            .all(|site| site["bonds"].as_u64().unwrap_or(0) > 0)
    );
}
