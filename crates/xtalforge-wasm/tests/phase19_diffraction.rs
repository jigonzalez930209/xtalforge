//! WASM neutron and electron diffraction exports (Task 24.10.1/24.10.2).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use wasm_bindgen::JsValue;
use wasm_bindgen_test::*;
use xtalforge_wasm::{electron_diffraction_info, neutron_powder_info};

const NACL_CIF: &str = include_str!("../../../tests/corpus/simple/NaCl.cif");

fn value(value: &JsValue) -> serde_json::Value {
    let text = js_sys::JSON::stringify(value)
        .expect("json")
        .as_string()
        .expect("string");
    serde_json::from_str(&text).expect("value")
}

#[wasm_bindgen_test]
fn neutron_and_electron_diffraction_exports() {
    let neutron = value(&neutron_powder_info(NACL_CIF, 1.54, 0.1).expect("neutron"));
    assert!(
        !neutron["reflections"]
            .as_array()
            .expect("reflections")
            .is_empty()
    );
    assert!(!neutron["points"].as_array().expect("points").is_empty());

    let electron =
        value(&electron_diffraction_info(NACL_CIF, "0,0,1", 200.0, 64).expect("electron"));
    assert!(!electron["spots"].as_array().expect("spots").is_empty());
}
