//! WASM magnetism and disorder surfaces (Phase 19).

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
    derivative_structures_info, disorder_groups_info, magnetic_orderings_info,
    magnetic_powder_info, orderings,
};

const SQS_CIF: &str = "data_sqs
_cell_length_a 4
_cell_length_b 4
_cell_length_c 4
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Zn1 Zn 0 0 0 0.5
O1 O 0 0 0 0.5
";

const ALLOY_CIF: &str = include_str!(concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/alloy_fcc_binary.cif"
));

const MCIF: &str = r"data_mn_test
_cell_length_a 5.0
_cell_length_b 4.0
_cell_length_c 8.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M 'P 1'
_space_group_name_Hall 'P 1'
loop_
_space_group_symop_magn_operation_xyz
'x,y,z,+1'
'-x,-y,z,-1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Mn1 Mn 0.0 0.0 0.0 1.0
Mn2 Mn 0.5 0.5 0.0 0.5
Fe2 Fe 0.5 0.5 0.0 0.5
O1 O 0.25 0.25 0.25 1.0
loop_
_atom_site_moment_label
_atom_site_moment_crystalaxis_x
_atom_site_moment_crystalaxis_y
_atom_site_moment_crystalaxis_z
Mn1 0.0 0.0 4.0
Mn2 0.0 0.0 -4.0
";

fn property(value: &JsValue, name: &str) -> JsValue {
    js_sys::Reflect::get(value, &JsValue::from_str(name)).expect(name)
}

#[wasm_bindgen_test]
fn disorder_groups_export() {
    let value = disorder_groups_info(MCIF).expect("disorder groups");
    let groups = property(&value, "groups");
    let groups: js_sys::Array = groups.unchecked_into();
    assert_eq!(groups.length(), 1);
    assert!(
        property(&value, "density")
            .as_f64()
            .unwrap_or(f64::NAN)
            .is_finite()
    );
    assert!(disorder_groups_info("not a structure").is_err());
}

#[wasm_bindgen_test]
fn derivative_structures_and_orderings_export() {
    let derivatives = derivative_structures_info(MCIF, 2, 2, None).expect("derivatives");
    let derivatives: js_sys::Array = derivatives.unchecked_into();
    assert!(derivatives.length() > 0);
    let part = derivative_structures_info(ALLOY_CIF, 3, 100, Some("part".to_owned()))
        .expect("part derivatives");
    let part: js_sys::Array = part.unchecked_into();
    assert_eq!(part.length(), 5);
    assert!(derivative_structures_info(ALLOY_CIF, 2, 8, Some("unknown".to_owned())).is_err());

    let orderings = orderings(
        SQS_CIF,
        "cif",
        "{\"supercell\":[2,1,1],\"max_orderings\":8}",
    )
    .expect("orderings");
    let orderings: serde_json::Value = serde_json::from_str(&orderings).expect("orderings JSON");
    assert_eq!(orderings["n_orderings"], 1);
}

const MAGNETIC_CIF: &str = "data_mn_test
_cell_length_a 5.0
_cell_length_b 4.0
_cell_length_c 8.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M 'P 1'
_space_group_name_Hall 'P 1'
loop_
_space_group_symop_magn_operation_xyz
'x,y,z,+1'
'-x,-y,z,-1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Mn1 Mn 0.0 0.0 0.0 1.0
O1 O 0.25 0.25 0.25 1.0
loop_
_atom_site_moment_label
_atom_site_moment_crystalaxis_x
_atom_site_moment_crystalaxis_y
_atom_site_moment_crystalaxis_z
Mn1 0.0 0.0 4.0
O1 0.0 0.0 0.0
";

#[wasm_bindgen_test]
fn magnetic_powder_export() {
    let pattern = magnetic_powder_info(MAGNETIC_CIF, 1.54, 0.2).expect("magnetic powder");
    let text = js_sys::JSON::stringify(&pattern).expect("stringify");
    let pattern: serde_json::Value =
        serde_json::from_str(&text.as_string().expect("text")).expect("json");
    assert!(pattern["reflections"].is_array());
    assert!(pattern["points"].is_array());
}

#[wasm_bindgen_test]
fn magnetic_orderings_export() {
    let orderings = magnetic_orderings_info(MCIF, 1, 4).expect("magnetic orderings");
    let text = js_sys::JSON::stringify(&orderings).expect("stringify");
    let orderings: serde_json::Value =
        serde_json::from_str(&text.as_string().expect("text")).expect("json");
    assert!(orderings.as_array().is_some_and(|items| !items.is_empty()));
}
