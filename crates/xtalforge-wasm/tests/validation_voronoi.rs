//! WASM validation of ordinary and radical Voronoi cells (Task 24.4.2).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use serde_json::Value;
use wasm_bindgen_test::*;
use xtalforge_wasm::{radical_voronoi, voronoi};

const BCC: &str = r#"data_bcc
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'P 1'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Fe1 Fe 0 0 0
Fe2 Fe 0.5 0.5 0.5
"#;

#[wasm_bindgen_test]
fn ordinary_cells_sum_to_the_bcc_volume() {
    let text = voronoi(BCC, "cif", 4.0).expect("voronoi");
    let report: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(report["cells"].as_array().map(Vec::len), Some(2));
    assert!((report["total_volume"].as_f64().unwrap() - 64.0).abs() <= 1e-9);
    for cell in report["cells"].as_array().unwrap() {
        assert!((cell["volume"].as_f64().unwrap() - 32.0).abs() <= 1e-9);
        assert_eq!(cell["neighbors"].as_array().map(Vec::len), Some(14));
    }
}

#[wasm_bindgen_test]
fn radical_cells_sum_to_the_bcc_volume() {
    let text = radical_voronoi(BCC, "cif", 4.0, vec![0.8, 0.4]).expect("radical voronoi");
    let report: Value = serde_json::from_str(&text).expect("json");
    assert!((report["total_volume"].as_f64().unwrap() - 64.0).abs() <= 1e-9);
    let mut volumes = report["cells"]
        .as_array()
        .unwrap()
        .iter()
        .map(|cell| cell["volume"].as_f64().unwrap())
        .collect::<Vec<_>>();
    volumes.sort_by(|first, second| first.partial_cmp(second).unwrap());
    assert!((volumes[0] - 29.124_608).abs() <= 1e-6);
    assert!((volumes[1] - 34.875_392).abs() <= 1e-6);
}

#[wasm_bindgen_test]
fn radical_voronoi_rejects_invalid_radii() {
    assert!(radical_voronoi(BCC, "cif", 4.0, vec![1.0]).is_err());
    assert!(radical_voronoi(BCC, "cif", 4.0, vec![1.0, -0.5]).is_err());
}
