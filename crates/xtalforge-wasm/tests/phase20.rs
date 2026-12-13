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
use xtalforge_wasm::{build_prototype_info, functionalize_sweep_info};

const CU_CIF: &str = include_str!("../../../tests/corpus/simple/Cu.cif");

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
