//! WASM Pawley test, run with `wasm-pack test --node`.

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
    powder_cells_info, powder_index_agreement_info, powder_lebail_info, powder_pawley_info,
    powder_pawley_width_info, rietx_inventory_info,
};

const CSCL_CIF: &str = "data_CsCl
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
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
Cs1 Cs 0 0 0 1
Cl1 Cl 0.5 0.5 0.5 1
";

fn property(value: &JsValue, name: &str) -> JsValue {
    js_sys::Reflect::get(value, &JsValue::from_str(name)).expect("property must exist")
}

fn as_array(value: &JsValue) -> js_sys::Array {
    value
        .clone()
        .dyn_into::<js_sys::Array>()
        .expect("the export must return a JavaScript array")
}

#[wasm_bindgen_test]
fn powder_lebail_returns_positive_intensities() {
    let structure = xtalforge::io::read_structure(CSCL_CIF, "cif").expect("CsCl");
    let pattern = xtalforge::analysis::calculate_pxrd(
        &structure,
        &xtalforge::analysis::PxrdOptions {
            radiation: xtalforge::analysis::Radiation::CuKa,
            two_theta_range: [10.0, 70.0],
            step: 0.02,
            fwhm: 0.1,
        },
    )
    .expect("pattern");
    let fwhm = 0.1_f64;
    let mut text = String::new();
    for step in 0..=3000 {
        let two_theta = 10.0 + step as f64 * 0.02;
        let mut intensity = 4.0 + 0.05 * (two_theta - 10.0);
        for reflection in &pattern.reflections {
            let delta = (two_theta - reflection.two_theta) / fwhm;
            let gaussian = (-4.0 * std::f64::consts::LN_2 * delta * delta).exp();
            let lorentzian = 1.0 / (1.0 + 4.0 * delta * delta);
            intensity += reflection.intensity * (0.5 * gaussian + 0.5 * lorentzian);
        }
        text.push_str(&format!("{two_theta:.6}\t{intensity:.8}\n"));
    }
    let value = powder_lebail_info(CSCL_CIF, &text).expect("Le Bail");
    assert!(property(&value, "rwp").as_f64().expect("rwp") < 0.15);
    let intensities = as_array(&property(&value, "intensities"));
    assert!(intensities.length() > 0);
    assert!(
        intensities
            .iter()
            .all(|value| value.as_f64().is_some_and(|value| value >= 0.0))
    );
    assert_eq!(
        as_array(&property(&value, "intensity_esds")).length(),
        intensities.length()
    );
}

#[wasm_bindgen_test]
fn powder_pawley_recovers_the_golden_pattern() {
    let golden: serde_json::Value = serde_json::from_str(include_str!(
        "../../../tests/golden/phase-7/pawley/one-atom-cubic.json"
    ))
    .unwrap();
    let cell = golden["cell"].as_array().unwrap();
    let value = |index: usize| cell[index].as_f64().unwrap();
    let cif = format!(
        "data_one\n_cell_length_a {}\n_cell_length_b {}\n_cell_length_c {}\n\
         _cell_angle_alpha {}\n_cell_angle_beta {}\n_cell_angle_gamma {}\n\
         loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\nC1 C 0 0 0 1\n",
        value(0),
        value(1),
        value(2),
        value(3),
        value(4),
        value(5)
    );
    let mut pattern = String::new();
    for peak in golden["peaks"].as_array().unwrap() {
        pattern.push_str(&format!(
            "{} {}\n",
            peak[0].as_f64().unwrap(),
            peak[1].as_f64().unwrap()
        ));
    }
    let result = powder_pawley_info(&cif, &pattern, "gaussian").expect("Pawley fit");
    let a = as_array(&property(&result, "cell"))
        .get(0)
        .as_f64()
        .unwrap();
    assert!((a - value(0)).abs() < 5e-3);
    let zero = property(&result, "zero_shift").as_f64().unwrap();
    assert!((zero - golden["zero_shift"].as_f64().unwrap()).abs() < 5e-3);
    assert!(property(&result, "rwp").as_f64().unwrap() < 0.02);
    assert_eq!(as_array(&property(&result, "reflections")).length(), 80);
}

#[wasm_bindgen_test]
fn powder_refine_reports_the_mccusker_stages() {
    let cif = include_str!("../../../tests/corpus/simple/TiO2.cif");
    let pattern = include_str!("../../../tests/golden/phase-7/rietveld/rutile.xy");
    let result = xtalforge_wasm::powder_refine_info(
        cif, pattern, true, false, false, true, true, true, false, true,
    )
    .expect("Rietveld refinement");
    let stages = as_array(&property(&result, "stages"));
    assert_eq!(stages.length(), 5);
    assert_eq!(stages.get(0).as_string().unwrap(), "pawley_cell");
    assert_eq!(stages.get(1).as_string().unwrap(), "background_scale");
    let esds = property(&result, "parameter_esds");
    assert!(!property(&esds, "zero").is_undefined());
    let rwp = property(&result, "rwp").as_f64().unwrap();
    assert!(rwp < 0.3, "Rwp {rwp}");
}

#[wasm_bindgen_test]
fn powder_automatic_returns_the_leading_cell_table() {
    let cif = include_str!("../../../tests/corpus/simple/TiO2.cif");
    let pattern = include_str!("../../../tests/golden/phase-7/rietveld/rutile.xy");
    let result = xtalforge_wasm::powder_automatic_info(cif, pattern).expect("automatic run");
    let rows = as_array(&property(&result, "leading_cells"));
    assert!(rows.length() > 0);
    let first = rows.get(0);
    assert!(
        !property(&first, "class_symbol")
            .as_string()
            .unwrap()
            .is_empty()
    );
    assert!(property(&first, "class_rank").as_f64().unwrap() >= 1.0);
    let groups = as_array(&property(&first, "space_groups"));
    assert!(groups.length() > 0);
    let group = groups.get(0);
    assert!(property(&group, "number").as_f64().unwrap() > 0.0);
    assert!(!property(&group, "symbol").as_string().unwrap().is_empty());
}

#[wasm_bindgen_test]
fn powder_cells_report_the_cubic_free_parameter() {
    let value = powder_cells_info(227).expect("cells");
    let free = property(&value, "free_parameters");
    let free: js_sys::Array = free.unchecked_into();
    assert_eq!(free.length(), 1);
    assert_eq!(free.get(0).as_string().as_deref(), Some("a"));
    assert_eq!(
        property(&value, "extinction").as_string().as_deref(),
        Some("F")
    );
    assert!(powder_cells_info(0).is_err());
}

#[wasm_bindgen_test]
fn rietx_inventory_is_exported() {
    let inventory = rietx_inventory_info().expect("rietx inventory");
    assert!(
        !property(&inventory, "name")
            .as_string()
            .unwrap_or_default()
            .is_empty()
    );
    assert!(
        !property(&inventory, "license")
            .as_string()
            .unwrap_or_default()
            .is_empty()
    );
    assert!(as_array(&property(&inventory, "capabilities")).length() > 0);
}

fn csc_pattern() -> String {
    let structure = xtalforge::io::read_structure(CSCL_CIF, "cif").expect("CsCl");
    let pattern = xtalforge::analysis::calculate_pxrd(
        &structure,
        &xtalforge::analysis::PxrdOptions {
            radiation: xtalforge::analysis::Radiation::CuKa,
            two_theta_range: [10.0, 70.0],
            step: 0.02,
            fwhm: 0.1,
        },
    )
    .expect("pattern");
    let fwhm = 0.1_f64;
    let mut text = String::new();
    for step in 0..=3000 {
        let two_theta = 10.0 + step as f64 * 0.02;
        let mut intensity = 4.0 + 0.05 * (two_theta - 10.0);
        for reflection in &pattern.reflections {
            let delta = (two_theta - reflection.two_theta) / fwhm;
            let gaussian = (-4.0 * std::f64::consts::LN_2 * delta * delta).exp();
            let lorentzian = 1.0 / (1.0 + 4.0 * delta * delta);
            intensity += reflection.intensity * (0.5 * gaussian + 0.5 * lorentzian);
        }
        text.push_str(&format!("{two_theta:.6}\t{intensity:.8}\n"));
    }
    text
}

#[wasm_bindgen_test]
fn powder_index_agreement_runs() {
    let pattern = csc_pattern();
    let value =
        powder_index_agreement_info(&pattern, 1.54184, 3, 0.05, 0.01).expect("indexing agreement");
    assert!(property(&value, "n_peaks").as_f64().unwrap_or(0.0) > 0.0);
    assert!(property(&value, "agree").as_bool().is_some());
    assert!(property(&value, "cubic_a").as_f64().is_some());
    assert!(powder_index_agreement_info("", 1.54184, 3, 0.05, 0.01).is_err());
}

#[wasm_bindgen_test]
fn powder_pawley_width_refines_size_and_strain() {
    let golden: serde_json::Value = serde_json::from_str(include_str!(
        "../../../tests/golden/phase-7/pawley/one-atom-cubic.json"
    ))
    .unwrap();
    let cell = golden["cell"].as_array().unwrap();
    let value = |index: usize| cell[index].as_f64().unwrap();
    let cif = format!(
        "data_one\n_cell_length_a {}\n_cell_length_b {}\n_cell_length_c {}\n\
         _cell_angle_alpha {}\n_cell_angle_beta {}\n_cell_angle_gamma {}\n\
         loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_fract_x\n\
         _atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\nC1 C 0 0 0 1\n",
        value(0),
        value(1),
        value(2),
        value(3),
        value(4),
        value(5)
    );
    let mut pattern = String::new();
    for peak in golden["peaks"].as_array().unwrap() {
        pattern.push_str(&format!(
            "{} {}\n",
            peak[0].as_f64().unwrap(),
            peak[1].as_f64().unwrap()
        ));
    }
    let result =
        powder_pawley_width_info(&cif, &pattern, "gaussian", true, true).expect("Pawley width fit");
    assert!(property(&result, "rwp").as_f64().unwrap() < 0.02);
    assert!(property(&result, "size").as_f64().is_some());
    assert!(property(&result, "strain").as_f64().is_some());
}
