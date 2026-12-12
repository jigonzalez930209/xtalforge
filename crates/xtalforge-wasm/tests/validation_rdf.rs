//! WASM validation of the RDF and fingerprints (Task 24.4.5).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use serde_json::Value;
use wasm_bindgen_test::*;
use xtalforge_wasm::{fingerprint_similarity, radial_distribution};

const RDF_JSON: &str = include_str!("../../../tests/reference/core/rdf.json");
const SI: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const SI_SOURCE: &str = include_str!("../../../tests/materials/variants/si/source.cif");
const SI_PRIMITIVE: &str = include_str!("../../../tests/materials/variants/si/primitive.cif");
const ANATASE: &str = include_str!("../../../tests/materials/anatase.cif");
const RUTILE: &str = include_str!("../../../tests/materials/rutile.cif");

#[wasm_bindgen_test]
fn rdf_matches_the_ase_fixture() {
    let document: Value = serde_json::from_str(RDF_JSON).expect("rdf fixture");
    let cases = document["cases"].as_array().expect("cases");
    let case = cases
        .iter()
        .find(|case| case["file"] == "tests/corpus/simple/Si.cif")
        .expect("silicon case");
    let text = radial_distribution(
        SI,
        "cif",
        case["r_max"].as_f64().unwrap(),
        case["bin_width"].as_f64().unwrap(),
        0,
    )
    .expect("rdf");
    let report: Value = serde_json::from_str(&text).expect("json");
    let actual = report["total"].as_array().expect("total");
    let expected = case["rdf"].as_array().expect("expected");
    assert_eq!(actual.len(), expected.len());
    for (actual, expected) in actual.iter().zip(expected) {
        assert!((actual.as_f64().unwrap() - expected.as_f64().unwrap()).abs() <= 1e-9);
    }
}

#[wasm_bindgen_test]
fn fingerprints_survive_the_cell_choice_and_separate_polymorphs() {
    assert!(fingerprint_similarity(SI_SOURCE, SI_PRIMITIVE, "cif", 6.0, 0.1).unwrap() >= 0.999);
    assert!(fingerprint_similarity(ANATASE, RUTILE, "cif", 6.0, 0.1).unwrap() < 0.95);
}
