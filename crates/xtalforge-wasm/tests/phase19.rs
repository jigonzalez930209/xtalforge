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
use xtalforge_wasm::disorder_groups_info;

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
