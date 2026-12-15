//! WASM symmetry integration tests.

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
    asymmetrize_info, asymmetrize_text, brillouin_zone, change_setting_info, change_setting_text,
    detect_symmetry, diagnose_info, kpath_info, layer_group_info, lower_to_subgroup_info,
    lower_to_subgroup_text, magnetic_group_info, pointgroup_info, primitive_info, primitive_text,
    reduce_info, reduce_text, set_space_group_info, set_space_group_text, spacegroup_info,
    standardize_info, standardize_text, subgroups_info, to_p1_info, to_p1_text,
    tolerance_ladder_info, wyckoff_info,
};

const NACL_CIF: &str = include_str!("../../../tests/corpus/simple/NaCl.cif");
const SI_CIF: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const TETRAGONAL_CIF: &str =
    include_str!("../../../tests/reference/symmetry/lowering/tetragonal.cif");
const ALUMINA_CIF: &str = include_str!("../../../tests/materials/al2o3.cif");
const OC_CIF: &str = include_str!("../../../tests/reference/symmetry/brillouin/oC.cif");
const MAGNDATA_CIF: &str = include_str!("../../../tests/external/magndata/0.1000.mcif");
const HBN_CIF: &str = include_str!("../../../tests/reference/symmetry/layers/hbn.cif");
const C60_XYZ: &str = include_str!("../../../tests/materials/molecules/c60.xyz");

fn property(value: &JsValue, name: &str) -> JsValue {
    js_sys::Reflect::get(value, &JsValue::from_str(name)).expect("property must exist")
}

#[wasm_bindgen_test]
fn symmetry_detection_returns_the_dataset() {
    let value = detect_symmetry(NACL_CIF, 0.001, None).expect("symmetry");
    assert_eq!(property(&value, "number").as_f64(), Some(225.0));
    assert_eq!(
        property(&value, "hm_symbol")
            .as_string()
            .as_deref()
            .map(|text| text.replace(' ', "")),
        Some("Fm-3m".to_owned())
    );
    let operations = property(&value, "operations");
    let operations: js_sys::Array = operations.unchecked_into();
    assert_eq!(operations.length(), 192);
    assert!(detect_symmetry("not a structure", 0.001, None).is_err());
}

#[wasm_bindgen_test]
fn symmetry_workflow_exports() {
    let p1 = to_p1_info(NACL_CIF).expect("p1");
    assert_eq!(property(&p1, "n_sites").as_f64(), Some(8.0));
    assert_eq!(property(&p1, "is_p1").as_bool(), Some(true));
    let p1_text = to_p1_text(NACL_CIF).expect("p1 text");
    assert!(p1_text.starts_with("data_"));
    assert_eq!(
        xtalforge::io::read_cif(&p1_text)
            .expect("p1 CIF")
            .sites()
            .len(),
        8
    );

    let asymmetric = asymmetrize_info(NACL_CIF, 0.001).expect("asymmetrize");
    assert_eq!(property(&asymmetric, "n_sites").as_f64(), Some(2.0));
    assert!(
        asymmetrize_text(NACL_CIF, 0.001)
            .expect("asymmetrize text")
            .starts_with("data_")
    );

    let report = set_space_group_info(NACL_CIF, "225", "impose").expect("set");
    assert!(
        set_space_group_text(NACL_CIF, "225", "impose")
            .expect("set text")
            .starts_with("data_")
    );
    let set_report = property(&report, "set_report");
    assert!(property(&set_report, "max_displacement").as_f64().is_some());
    assert!(set_space_group_info(NACL_CIF, "225", "bad-mode").is_err());
}

#[wasm_bindgen_test]
fn subgroup_exports() {
    let groups = subgroups_info(525, 1e-5).expect("subgroups");
    let mut indices = Vec::new();
    for group in groups.iter() {
        if property(&group, "depth").as_f64() == Some(1.0)
            && property(&group, "index").as_f64().unwrap_or(0.0) > 1.0
        {
            indices.push(property(&group, "index").as_f64().unwrap() as usize);
        }
    }
    indices.sort_unstable();
    assert_eq!(indices, vec![2, 2, 2, 3, 4]);
    let value = lower_to_subgroup_info(NACL_CIF, 216, 0.5).expect("lower");
    assert_eq!(
        property(&value, "hall").as_string().as_deref(),
        Some("F -4 2 3")
    );
    assert!(lower_to_subgroup_info(NACL_CIF, 216, 0.0).is_err());
    let value = lower_to_subgroup_info(TETRAGONAL_CIF, 123, 1e-3).expect("tetragonal lower");
    assert_eq!(
        property(&value, "hall").as_string().as_deref(),
        Some("-P 4 2")
    );
    let text = lower_to_subgroup_text(TETRAGONAL_CIF, 123, 1e-3).expect("tetragonal text");
    assert!(text.starts_with("data_"));
    let dataset = detect_symmetry(&text, 1e-3, None).expect("detect lowered");
    assert_eq!(property(&dataset, "number").as_f64(), Some(123.0));
}

#[wasm_bindgen_test]
fn symmetry_analysis_exports() {
    let standard = standardize_info(NACL_CIF, 0.001).expect("standardize");
    assert_eq!(property(&standard, "n_sites").as_f64(), Some(2.0));
    let text = standardize_text(NACL_CIF, 0.001).expect("standardize text");
    assert!(text.starts_with("data_"));
    let primitive = primitive_info(NACL_CIF, 0.001).expect("primitive");
    assert!(property(&primitive, "volume").as_f64().unwrap_or(0.0) > 0.0);
    let reduced = reduce_info(NACL_CIF, "niggli").expect("reduce");
    assert!(property(&reduced, "determinant").as_f64().is_some());
    let wyckoff = wyckoff_info(NACL_CIF, 0.001).expect("wyckoff");
    assert!(wyckoff.length() > 0);
    let zone = brillouin_zone(NACL_CIF).expect("zone");
    let faces = property(&zone, "faces");
    let faces: js_sys::Array = faces.unchecked_into();
    assert_eq!(faces.length(), 14);
    let vertices = property(&zone, "vertices");
    let vertices: js_sys::Array = vertices.unchecked_into();
    assert_eq!(vertices.length(), 24);
    let zone = brillouin_zone(ALUMINA_CIF).expect("alumina zone");
    let faces = property(&zone, "faces");
    let faces: js_sys::Array = faces.unchecked_into();
    assert_eq!(faces.length(), 14);
    let vertices = property(&zone, "vertices");
    let vertices: js_sys::Array = vertices.unchecked_into();
    assert_eq!(vertices.length(), 24);
    let ladder = tolerance_ladder_info(NACL_CIF).expect("ladder");
    assert_eq!(ladder.length(), 1);
    let first = ladder.get(0);
    assert_eq!(property(&first, "number").as_f64(), Some(225.0));
    assert_eq!(property(&first, "hall_number").as_f64(), Some(523.0));
    let diagnostics = diagnose_info(NACL_CIF, "225").expect("diagnose");
    assert!(
        property(&diagnostics, "max_displacement")
            .as_f64()
            .unwrap_or(1.0)
            < 1e-6
    );
    let atoms = property(&diagnostics, "atoms");
    let atoms: js_sys::Array = atoms.unchecked_into();
    assert_eq!(atoms.length(), 8);
}

#[wasm_bindgen_test]
fn layer_group_export() {
    let layer = "data_layer\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 20\n                 _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n                 loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n                 _atom_site_fract_y\n_atom_site_fract_z\nC1 C 0 0 0\nC2 C 0.5 0.5 0\n";
    let value = layer_group_info(layer, 1e-3).expect("layer group");
    assert!(property(&value, "number").as_f64().unwrap_or(0.0) >= 1.0);
    assert!(layer_group_info(layer, 0.0).is_err());
    let value = layer_group_info(HBN_CIF, 1e-3).expect("hbn layer group");
    assert_eq!(property(&value, "number").as_f64(), Some(78.0));
    let groups = xtalforge_wasm::layer_groups_info().expect("layer groups");
    let groups: js_sys::Array = groups.unchecked_into();
    assert_eq!(groups.length(), 80);
}

#[wasm_bindgen_test]
fn spacegroup_catalogue_export() {
    let value = spacegroup_info("225").expect("spacegroup");
    assert_eq!(property(&value, "number").as_f64(), Some(225.0));
    let wyckoffs = property(&value, "wyckoffs");
    let wyckoffs: js_sys::Array = wyckoffs.unchecked_into();
    assert_eq!(wyckoffs.length(), 12);
    let conditions = property(&value, "reflection_conditions");
    let absent = property(&conditions, "absent");
    let absent: js_sys::Array = absent.unchecked_into();
    assert!(absent.length() > 0);
    assert!(spacegroup_info("not-a-group").is_err());
}

#[wasm_bindgen_test]
fn magnetic_group_export() {
    let text = "data_mag\n_cell_length_a 4\n_cell_length_b 4\n_cell_length_c 4\n                _cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n                loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n                _atom_site_fract_y\n_atom_site_fract_z\nFe1 Fe 0 0 0\n";
    let value = magnetic_group_info(text, 1e-3);
    // A zero moment is a valid non-magnetic input; either the search succeeds
    // with UNI 1 or moyo rejects the trivial case.
    if let Ok(value) = value {
        assert!(property(&value, "uni_number").as_f64().unwrap_or(0.0) >= 1.0);
    }
    let value = magnetic_group_info(MAGNDATA_CIF, 1e-3).expect("magndata magnetic group");
    assert_eq!(
        property(&value, "bns_number").as_string().as_deref(),
        Some("4.9")
    );
    assert_eq!(property(&value, "uni_number").as_f64(), Some(16.0));
    assert_eq!(property(&value, "operations").as_f64(), Some(4.0));
}

#[wasm_bindgen_test]
fn change_setting_export() {
    let value = change_setting_info(SI_CIF, 526).expect("setting");
    assert!(
        change_setting_text(SI_CIF, 526)
            .expect("setting text")
            .starts_with("data_")
    );
    assert_eq!(
        property(&value, "hall").as_string().as_deref(),
        Some("-F 4vw 2vw 3")
    );
    assert!(change_setting_info(SI_CIF, 0).is_err());
}

#[wasm_bindgen_test]
fn kpath_export() {
    let value = kpath_info(SI_CIF).expect("kpath");
    assert_eq!(
        property(&value, "bravais").as_string().as_deref(),
        Some("cF")
    );
    let points = property(&value, "special_points");
    assert!(property(&points, "L").is_object());
    let value = kpath_info(ALUMINA_CIF).expect("alumina kpath");
    assert_eq!(
        property(&value, "bravais").as_string().as_deref(),
        Some("hR")
    );
    let points = property(&value, "special_points");
    assert!(property(&points, "B").is_object());
    let value = kpath_info(OC_CIF).expect("oC kpath");
    assert_eq!(
        property(&value, "bravais").as_string().as_deref(),
        Some("oC")
    );
}

#[wasm_bindgen_test]
fn molecular_point_group_export() {
    let text = "3\nwater\nO 0.0 0.0 0.0\nH 0.757 0.586 0.0\nH -0.757 0.586 0.0\n";
    let group = pointgroup_info(text, 1e-3).expect("point group");
    assert_eq!(
        property(&group, "schoenflies").as_string().as_deref(),
        Some("C2v")
    );
    let group = pointgroup_info(C60_XYZ, 0.3).expect("C60 point group");
    assert_eq!(
        property(&group, "schoenflies").as_string().as_deref(),
        Some("Ih")
    );
    assert_eq!(property(&group, "order").as_f64(), Some(120.0));
    for (text, symbol, inversion) in [
        (
            "3\nCO2\nC 0.0 0.0 0.0\nO 0.0 0.0 1.1621\nO 0.0 0.0 -1.1621\n",
            "D*h",
            true,
        ),
        (
            "3\nHCN\nC 0.0 0.0 0.0\nH 0.0 0.0 1.064\nN 0.0 0.0 -1.156\n",
            "C*v",
            false,
        ),
    ] {
        let group = pointgroup_info(text, 1e-3).expect("linear point group");
        assert_eq!(
            property(&group, "schoenflies").as_string().as_deref(),
            Some(symbol)
        );
        assert_eq!(property(&group, "order").as_f64(), Some(0.0));
        assert_eq!(property(&group, "has_inversion").as_bool(), Some(inversion));
    }
}

#[wasm_bindgen_test]
fn primitive_and_reduce_text_return_cif() {
    let primitive = primitive_text(NACL_CIF, 0.001).expect("primitive text");
    assert!(primitive.starts_with("data_"));
    let reduced = reduce_text(NACL_CIF, "niggli").expect("reduce text");
    assert!(reduced.starts_with("data_"));
    assert!(reduce_text(NACL_CIF, "unknown").is_err());
}

#[wasm_bindgen_test]
fn angle_tolerance_degrees_are_accepted() {
    let with_degrees = detect_symmetry(NACL_CIF, 0.001, Some(5.0)).expect("degrees");
    let value: serde_json::Value = serde_json::from_str(
        js_sys::JSON::stringify(&with_degrees)
            .expect("stringify")
            .as_string()
            .expect("text")
            .as_str(),
    )
    .expect("JSON");
    assert_eq!(value["number"], 225);
}
