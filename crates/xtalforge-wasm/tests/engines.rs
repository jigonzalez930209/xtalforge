//! WASM engine surfaces (Phase 18).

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
    engine_bands_info, engine_dos_info, engine_failures_info, engine_input_set_info,
    engine_parse_info, engine_presets_info, engine_script_info,
};

const SI_CIF: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const EIGENVAL: &str =
    include_str!("../../../crates/xtalforge-engines/tests/fixtures/engines/vasp/EIGENVAL");
const DOSCAR: &str =
    include_str!("../../../crates/xtalforge-engines/tests/fixtures/engines/vasp/DOSCAR");

fn property(value: &JsValue, name: &str) -> JsValue {
    js_sys::Reflect::get(value, &JsValue::from_str(name)).expect(name)
}

#[wasm_bindgen_test]
fn engine_exports_run() {
    let presets = engine_presets_info().expect("presets");
    let presets: js_sys::Array = presets.unchecked_into();
    assert!(presets.length() >= 20);
    assert!(
        presets
            .iter()
            .any(|item| property(&item, "name").as_string().is_some())
    );

    let failures = engine_failures_info().expect("failures");
    let failures: js_sys::Array = failures.unchecked_into();
    assert!(failures.length() > 0);

    let input = engine_input_set_info(SI_CIF, "cif", "vasp/relax", "{}").expect("input set");
    assert_eq!(
        property(&input, "preset").as_string().as_deref(),
        Some("vasp/relax")
    );
    let files = property(&input, "files");
    let files: js_sys::Array = files.unchecked_into();
    assert_eq!(files.length(), 4);

    let parsed = engine_parse_info(EIGENVAL, "vasp-eigenval").expect("parse");
    assert!(property(&parsed, "bands").is_object());
    let bands = engine_bands_info(EIGENVAL, "vasp-eigenval").expect("bands");
    assert!(property(&bands, "gap").is_object());
    let dos = engine_dos_info(DOSCAR, "vasp-doscar", 0.1).expect("DOS");
    assert!(!property(&dos, "smeared").is_undefined());
    let script = engine_script_info("slurm", "xtalforge info a.cif", "normal", 1, "01:00:00")
        .expect("script");
    assert!(script.contains("#SBATCH"));
    assert!(engine_parse_info(EIGENVAL, "nope").is_err());
}
