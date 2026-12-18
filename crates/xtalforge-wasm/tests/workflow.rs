//! WASM in-memory workflow surface (Phase 17).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use serde_json::Value;
use wasm_bindgen_test::*;
use xtalforge_wasm::run_workflow_memory;

const NACL: &str = include_str!("../../../tests/corpus/simple/NaCl.cif");

#[wasm_bindgen_test]
fn memory_workflow_runs() {
    let workflow = r#"{
        "workflow_version": 1,
        "name": "memory",
        "steps": [
            {"kind": "read", "path": "input.cif"},
            {"kind": "analyse", "name": "summary", "verb": "info"}
        ]
    }"#;
    let files = serde_json::json!({"input.cif": NACL}).to_string();
    let result = run_workflow_memory(workflow, &files).expect("workflow");
    let json = js_sys::JSON::stringify(&result).expect("stringify");
    let value: Value =
        serde_json::from_str(json.as_string().expect("text").as_str()).expect("JSON");
    assert_eq!(value["report"]["succeeded"], 1);
    assert!(value["outputs"].is_object());
}
