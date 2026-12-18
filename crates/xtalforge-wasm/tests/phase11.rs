//! WASM integration tests for the Phase 11 usability exports.

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use serde_json::Value;
use wasm_bindgen_test::*;
use xtalforge_wasm::{
    Structure, deprecation_warning, error_category, fragment_info, fragment_library_info,
    mesh_buffers, mesh_gltf, mesh_obj, molecule_from_smiles, place_guest_info, pxrd_buffers, read,
    scene_buffers, sketch_roundtrip, substitute_info,
};

const SI_CIF: &str = include_str!("../../../tests/corpus/simple/Si.cif");

#[wasm_bindgen_test]
fn read_alias_and_molecule_export() {
    let summary = read(SI_CIF, "cif").expect("read");
    assert!(!summary.is_undefined());
    let molecule = molecule_from_smiles("c1ccccc1", "{}").expect("molecule");
    let molecule: Value = serde_json::from_str(&molecule).expect("json");
    assert_eq!(molecule["schema_version"], 1);
}

#[wasm_bindgen_test]
fn structure_adds_hydrogens() {
    let handle = Structure::from_text("1\nmethane\nC 0 0 0\n", "xyz").expect("handle");
    let filled = handle.add_hydrogens(1.09).expect("hydrogens");
    assert_eq!(filled.n_sites(), 5);
}

#[wasm_bindgen_test]
fn sketch_and_fragments_and_substitution() {
    assert!(!sketch_roundtrip("c1ccccc1").unwrap_or_default().is_empty());
    assert_eq!(
        sketch_roundtrip("F[C@H](CCCC1C)1").expect("chiral sketch"),
        "F[C@@H]1CCCC1C"
    );
    let fragments = fragment_library_info().expect("fragments");
    let fragments: Value = serde_json::from_str(&fragments).expect("json");
    assert_eq!(fragments.as_array().map(Vec::len), Some(49));
    let phenyl = fragment_info("Phenyl", "{}").expect("fragment");
    let phenyl: Value = serde_json::from_str(&phenyl).expect("json");
    let sites = phenyl["structure"]["sites"].as_array().expect("sites");
    assert_eq!(sites.len(), 7);
    assert_eq!(
        sites.iter().filter(|site| site["element"] == "X").count(),
        1
    );
    let replaced = substitute_info(SI_CIF, "cif", 0, "Ge").expect("substitute");
    let replaced: Value = serde_json::from_str(&replaced).expect("json");
    assert!(
        replaced["structure"]["sites"]
            .as_array()
            .is_some_and(|list| list.iter().any(|site| site["element"] == "Ge"))
    );
    let guest =
        place_guest_info(SI_CIF, "cif", r#"[["O",[0.0,0.0,0.0]]]"#, 4.0, 1.0).expect("guest");
    let guest: Value = serde_json::from_str(&guest).expect("json");
    assert!(
        guest["structure"]["sites"]
            .as_array()
            .is_some_and(|list| list.iter().any(|site| site["element"] == "O"))
    );
    deprecation_warning("old_name", "new_name");
}

#[wasm_bindgen_test]
fn structure_handle_and_typed_buffers() {
    let handle = Structure::from_text(SI_CIF, "cif").expect("handle");
    assert_eq!(handle.n_atoms().unwrap_or(0), 8);
    assert_eq!(
        handle.positions().map(|array| array.length()).unwrap_or(0),
        24
    );
    assert_eq!(handle.cell().length(), 9);
    let supercell = handle.supercell(2, 1, 1).expect("supercell");
    assert_eq!(supercell.n_atoms().unwrap_or(0), 16);
    assert!(
        !handle
            .ff_charges("eqeq", 0.0)
            .expect("charges")
            .is_undefined()
    );
    let porosity = handle.porosity(1.0, 1.2).expect("porosity");
    assert!(!porosity.is_undefined());
    for field in [
        "mc_accessible_surface_area",
        "mc_asa_per_mass",
        "mc_accessible_volume",
        "mc_probe_occupiable_volume",
        "mc_pov_per_mass",
        "zeo_channel_dimension",
    ] {
        let value = js_sys::Reflect::get(&porosity, &wasm_bindgen::JsValue::from_str(field))
            .expect("porosity field");
        assert!(
            value.as_f64().is_some_and(f64::is_finite),
            "missing {field}"
        );
    }
    assert!(
        handle
            .mof_pores_json(1.0, 1.2)
            .expect("mof pores")
            .contains("\"mc_accessible_volume\"")
    );
    assert!(
        handle
            .voronoi_json(4.0)
            .expect("voronoi")
            .contains("\"cells\"")
    );
    assert!(
        handle
            .mof_check_json()
            .expect("mof check")
            .contains("\"findings\"")
    );
    assert!(handle.wyckoff_assignments(1e-3).expect("wyckoff").length() >= 1);
    let buffers = scene_buffers(SI_CIF, "cif").expect("scene buffers");
    assert!(!buffers.is_undefined());
    let pattern = pxrd_buffers(SI_CIF, "cif").expect("pattern buffers");
    assert!(!pattern.is_undefined());
    let mesh = mesh_buffers(SI_CIF, "cif").expect("mesh buffers");
    assert!(!mesh.is_undefined());
}

#[wasm_bindgen_test]
fn mesh_text_exports_return_obj_and_gltf() {
    let obj = mesh_obj(SI_CIF, "ball-stick", 0.4).expect("OBJ");
    assert!(obj.contains("\nv "));
    assert!(obj.contains("\nvn "));
    let gltf = mesh_gltf(SI_CIF, "ball-stick", 0.4).expect("glTF");
    assert!(gltf.contains("\"meshes\""));
    assert!(mesh_obj(SI_CIF, "unknown", 0.4).is_err());
}

#[wasm_bindgen_test]
fn error_category_export() {
    let input = [
        "invalid_input",
        "invalid_argument",
        "unknown_verb",
        "unknown_document",
        "no_document",
        "io",
        "typing",
        "unknown_element",
        "unknown_type",
        "topology",
        "unknown_calculator",
        "unknown_topology",
        "unknown_block",
        "unknown_preset",
        "unknown_override",
        "workflow_parse",
        "workflow_invalid",
        "workflow_version",
        "inputs",
        "checkpoint",
    ];
    for code in input {
        assert_eq!(error_category(code), "input", "{code}");
    }
    for code in [
        "quantum",
        "engine_parse",
        "engine_missing",
        "engine_job",
        "engine_unavailable",
    ] {
        assert_eq!(error_category(code), "engine", "{code}");
    }
    assert_eq!(error_category("limit_exceeded"), "limit");
    assert_eq!(error_category("symmetry"), "numerical");
    assert_eq!(error_category("unsupported"), "unsupported");
    for code in [
        "data",
        "data_compression",
        "data_checksum",
        "data_digest",
        "data_json",
        "json",
        "analysis",
        "unknown_code",
    ] {
        assert_eq!(error_category(code), "internal", "{code}");
    }
}
