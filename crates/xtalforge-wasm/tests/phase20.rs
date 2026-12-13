//! WASM generation surfaces (Phase 20).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use wasm_bindgen::JsCast;
use wasm_bindgen::JsValue;
use wasm_bindgen_test::*;
use xtalforge_wasm::{
    build_prototype_info, functionalize_sweep_info, identify_prototype_info,
    prototype_library_info, substitution_candidates_info,
};

const CU_CIF: &str = include_str!("../../../tests/corpus/simple/Cu.cif");
const NACL_CIF: &str = include_str!("../../../tests/corpus/simple/NaCl.cif");

fn property(value: &JsValue, name: &str) -> JsValue {
    js_sys::Reflect::get(value, &JsValue::from_str(name)).expect(name)
}

#[wasm_bindgen_test]
fn prototypes_and_functionalization_sweep_export() {
    let b1 = build_prototype_info("B1", 1.0).expect("B1");
    let sites = property(&b1, "sites");
    let sites: js_sys::Array = sites.unchecked_into();
    assert_eq!(sites.length(), 2);

    let sweep =
        functionalize_sweep_info(CU_CIF, "[\"amino\",\"fluorine\"]", "[0.0,1.0]", 7.0, false)
            .expect("functionalization sweep");
    let records = property(&sweep, "records");
    let records: js_sys::Array = records.unchecked_into();
    assert_eq!(records.length(), 4);
    let built = property(&sweep, "built").as_f64().unwrap_or(-1.0);
    let failed = property(&sweep, "failed").as_f64().unwrap_or(-1.0);
    assert_eq!(built + failed, 4.0);
    assert!(build_prototype_info("ZZ", 1.0).is_err());
}

#[wasm_bindgen_test]
fn prototype_library_identification_and_substitution_export() {
    let library = prototype_library_info().expect("library");
    let library: js_sys::Array = library.unchecked_into();
    assert!(library.length() >= 19);

    let identified = identify_prototype_info(NACL_CIF, 0.3).expect("identify");
    assert_eq!(
        property(&identified, "label").as_string().as_deref(),
        Some("B1")
    );

    let substitutions =
        substitution_candidates_info(NACL_CIF, 0.4, 4, false).expect("substitutions");
    let candidates = property(&substitutions, "candidates");
    let candidates: js_sys::Array = candidates.unchecked_into();
    assert!(candidates.length() > 0);
}
