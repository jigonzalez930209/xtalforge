//! WASM ML, Parquet and ONNX tests (Phase 21).

#![cfg(all(target_arch = "wasm32", feature = "full"))]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use wasm_bindgen::JsValue;
use wasm_bindgen_test::*;
use xtalforge_wasm::{
    acsf_descriptor_info, crystal_graph_info, mbtr_descriptor_info, ml_active_workflow_info,
    ml_import_info, ml_parquet_read_info, ml_parquet_write_info, ml_predict_info, ml_select_info,
    ml_split_info, mof_ml_features_info, onnx_energy_info, onnx_predict_info, soap_descriptor_info,
};

const MODEL: &[u8] = include_bytes!("../../xtalforge-ml/data/onnx_linear.onnx");
const SI_CIF: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const QUARTZ_CIF: &str = include_str!("../../../tests/materials/quartz.cif");
const ZNO_CIF: &str = include_str!("../../../tests/materials/zno.cif");
const RUTILE_CIF: &str = include_str!("../../../tests/materials/rutile.cif");

fn property(value: &JsValue, name: &str) -> JsValue {
    js_sys::Reflect::get(value, &JsValue::from_str(name)).expect("property")
}

#[wasm_bindgen_test]
fn ml_exports_run() {
    let graph = crystal_graph_info(SI_CIF, 4.0, Some(4)).expect("graph");
    assert!(property(&graph, "edge_index").is_object());
    let soap = soap_descriptor_info(SI_CIF, 4.0, 2, 1, 0.5, true).expect("soap");
    assert_eq!(property(&soap, "n_features").as_f64(), Some(6.0));
    let acsf = acsf_descriptor_info(SI_CIF, 5.0, true).expect("acsf");
    assert_eq!(property(&acsf, "n_features").as_f64(), Some(5.0));
    let mbtr = mbtr_descriptor_info(SI_CIF, 8.0, 8, 0.1, true).expect("mbtr");
    let features = js_sys::Array::from(&property(&mbtr, "features"));
    assert_eq!(features.length(), 16);
    assert!(
        features
            .iter()
            .all(|value| value.as_f64().is_some_and(f64::is_finite))
    );

    let dataset = xtalforge::analysis::dataset::Dataset::from_records(
        "wasm",
        vec![
            xtalforge::analysis::dataset::DatasetRecord::new(
                "a",
                xtalforge::io::read_structure(SI_CIF, "cif").expect("structure"),
            )
            .expect("record"),
        ],
    )
    .expect("dataset");
    let jsonl = dataset.to_json_lines().expect("jsonl");
    let bytes = ml_parquet_write_info(&jsonl).expect("parquet write");
    let restored = ml_parquet_read_info(&bytes).expect("parquet read");
    let text = property(&restored, "dataset").as_string().expect("dataset");
    assert!(text.contains("\"id\":\"a\""));
}

#[wasm_bindgen_test]
fn crystal_graph_non_cubic_images() {
    for (text, expected) in [(QUARTZ_CIF, 408), (ZNO_CIF, 188), (RUTILE_CIF, 276)] {
        let graph = crystal_graph_info(text, 5.0, None).expect("graph");
        for key in ["edge_index", "edge_images", "distances"] {
            let values = js_sys::Array::from(&property(&graph, key));
            assert_eq!(values.length(), expected, "{key}");
        }
    }
}

#[wasm_bindgen_test]
fn mof_ml_features_exports_run() {
    let features = mof_ml_features_info(SI_CIF, 3, false).expect("MOF features");
    let values = js_sys::Array::from(&property(&features, "features"));
    assert_eq!(values.length(), 12);
    assert!(
        values
            .iter()
            .all(|value| value.as_f64().is_some_and(f64::is_finite))
    );
}

#[wasm_bindgen_test]
fn ml_inference_exports_run() {
    let model = r#"{"name":"m","weights":[1.0,2.0],"bias":0.5,"mean":[],"scale":[]}"#;
    let prediction = ml_predict_info(model, "[1.0,2.0]").expect("predict");
    assert_eq!(
        property(&prediction, "name").as_string().as_deref(),
        Some("m")
    );
    let value = property(&prediction, "value").as_f64().expect("value");
    assert!((value - 5.5).abs() < 1e-12);

    let selected = ml_select_info(
        "[[0,0],[1,0],[5,5],[5.1,5]]",
        "[0.1,0.9,0.2,0.8]",
        2,
        "uncertainty",
        0.0,
    )
    .expect("select");
    let selected = js_sys::Array::from(&selected);
    assert_eq!(selected.length(), 2);
    assert_eq!(selected.get(0).as_f64(), Some(1.0));
    assert_eq!(selected.get(1).as_f64(), Some(3.0));

    let workflow =
        ml_active_workflow_info("al", "d.jsonl", "m.json", 4, 2, None).expect("workflow");
    let text = js_sys::JSON::stringify(&workflow)
        .expect("json")
        .as_string()
        .expect("string");
    assert!(text.contains("\"seed\":0"));
}

#[wasm_bindgen_test]
fn onnx_exports_run() {
    let values = onnx_predict_info(MODEL, "[0,0,0,2,0,0]", 6).expect("predict");
    let array = js_sys::Array::from(&values);
    let value = array.get(0).as_f64().expect("value");
    assert!((value - 0.2).abs() < 1e-5);
    let poscar = "C2\n1.0\n20 0 0\n0 20 0\n0 0 20\nC\n2\nDirect\n0 0 0\n0.1 0 0\n";
    let energy = onnx_energy_info(poscar, MODEL, 6, 0.001).expect("energy");
    assert!((energy - 0.2).abs() < 1e-5);
}

#[wasm_bindgen_test]
fn ml_import_and_split_exports() {
    let extxyz = "2\nLattice=\"5.43 0 0 0 5.43 0 0 0 5.43\" Properties=species:S:1:pos:R:3 pbc=\"T T T\"\nSi 0 0 0\nSi 1.35 1.35 1.35\n";
    let imported = ml_import_info(extxyz, "extxyz", "si").expect("import");
    assert_eq!(property(&imported, "n_records").as_f64(), Some(1.0));
    let dataset = property(&imported, "dataset").as_string().expect("dataset");
    let split = ml_split_info(&dataset, "cluster", 0.5, 0.25, 0.25, 7.0).expect("split");
    let labels = property(&split, "labels");
    assert_eq!(js_sys::Array::from(&labels).length(), 1);
    let groups = property(&split, "groups");
    assert_eq!(js_sys::Array::from(&groups).length(), 1);

    let optimade = r#"{"data":[{"id":"disordered","attributes":{"lattice_vectors":[[5,0,0],[0,5,0],[0,0,5]],"cartesian_site_positions":[[0,0,0],[2.5,2.5,2.5]],"species":[{"name":"FeMn","chemical_symbols":["Fe","Mn"],"concentration":[0.5,0.5]},{"name":"O","chemical_symbols":["O"],"concentration":[1.0]}],"species_at_sites":["FeMn","O"]}}]}"#;
    let imported = ml_import_info(optimade, "optimade", "disordered").expect("optimade");
    assert_eq!(property(&imported, "n_records").as_f64(), Some(1.0));
    let dataset = property(&imported, "dataset").as_string().expect("dataset");
    assert!(dataset.contains("\"element\":\"Fe\""));
    assert!(dataset.contains("\"element\":\"Mn\""));
    assert!(dataset.contains("\"occupancy\":0.5"));
}
