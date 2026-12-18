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
    build_mof_text, build_prototype_info, evolutionary_search_info, functionalize_sweep_info,
    generate_crystal_info, generate_layer_crystal_info, generate_molecule_crystal_info,
    generate_rod_crystal_info, identify_prototype_info, mof_dataset_info, prototype_library_info,
    random_search_info, search_workflow_info, substitution_candidates_info,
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

fn to_json(value: &JsValue) -> serde_json::Value {
    let text = js_sys::JSON::stringify(value).expect("stringify");
    serde_json::from_str(text.as_string().expect("text").as_str()).expect("JSON")
}

#[wasm_bindgen_test]
fn crystal_and_search_generators_export() {
    let crystal =
        generate_crystal_info("{\"Na\":4,\"Cl\":4}", 225, 7.0, 20.0, 1.0, 64).expect("crystal");
    let crystal = to_json(&crystal);
    assert_eq!(crystal["space_group"], 225);

    let layer =
        generate_layer_crystal_info("{\"C\":1,\"N\":1}", 1, 7.0, 10.0, 1.0, 64).expect("layer");
    let layer = to_json(&layer);
    assert!(layer["structure"]["sites"].is_array());

    let rod = generate_rod_crystal_info("{\"Si\":1}", 1, 7.0, 5.0, 1.0, 64).expect("rod");
    let rod = to_json(&rod);
    assert!(rod["structure"]["sites"].is_array());

    let methane = "5\nmethane\nC 0 0 0\nH 0.629 0.629 0.629\nH -0.629 -0.629 0.629\nH -0.629 0.629 -0.629\nH 0.629 -0.629 -0.629\n";
    let molecule =
        generate_molecule_crystal_info(methane, 1, 1, 7.0, 20.0, 1.0, 64).expect("molecule");
    let molecule = to_json(&molecule);
    assert_eq!(molecule["molecules_per_cell"], 1);

    let random = random_search_info("{\"Na\":4,\"Cl\":4}", "[225]", 2, 3.0, false, false, 10)
        .expect("random search");
    let random = to_json(&random);
    assert_eq!(random["generated"], 2);

    let evolved = evolutionary_search_info("{\"Na\":4,\"Cl\":4}", "[225]", 2, 1, 3.0, false, 5)
        .expect("evolutionary search");
    let evolved = to_json(&evolved);
    assert_eq!(evolved["generations"].as_array().map(Vec::len), Some(2));

    let workflow = search_workflow_info(
        "random",
        "seed.cif",
        "{\"n_structures\":1}",
        None,
        "out.json",
        "wf",
    )
    .expect("workflow");
    let workflow = to_json(&workflow);
    assert_eq!(workflow["workflow_version"], 1);
}

#[wasm_bindgen_test]
fn mof_builder_and_dataset_exports() {
    let cif = build_mof_text("pcu", "Zn4O", "benzene").expect("MOF text");
    assert!(cif.starts_with("data_"));
    let dataset = mof_dataset_info(
        "[\"pcu\"]",
        "[\"Zn4O\"]",
        "[\"benzene\"]",
        1,
        false,
        false,
        0.0,
    )
    .expect("MOF dataset");
    let dataset = to_json(&dataset);
    assert_eq!(dataset["records"].as_array().map(Vec::len), Some(1));
}
