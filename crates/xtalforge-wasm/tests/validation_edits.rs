//! WASM validation of interpolation and edits (Task 24.4.6).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use serde_json::Value;
use wasm_bindgen_test::*;
use xtalforge_wasm::{deform, edit_structure, interpolate, rattle};

const INTERPOLATE: &str = include_str!("../../../tests/reference/core/interpolate.json");
const SILICON: &str = include_str!("../../../tests/materials/variants/si/primitive.cif");

fn cif(case: &Value, coordinates: &Value) -> String {
    let parameters = case["parameters"].as_array().unwrap();
    let mut lines = vec![
        "data_case".to_owned(),
        format!("_cell_length_a {}", parameters[0]),
        format!("_cell_length_b {}", parameters[1]),
        format!("_cell_length_c {}", parameters[2]),
        format!("_cell_angle_alpha {}", parameters[3]),
        format!("_cell_angle_beta {}", parameters[4]),
        format!("_cell_angle_gamma {}", parameters[5]),
        "_symmetry_space_group_name_H-M 'P 1'".to_owned(),
        "loop_".to_owned(),
        "_atom_site_label".to_owned(),
        "_atom_site_type_symbol".to_owned(),
        "_atom_site_fract_x".to_owned(),
        "_atom_site_fract_y".to_owned(),
        "_atom_site_fract_z".to_owned(),
    ];
    for (index, (element, frac)) in case["elements"]
        .as_array()
        .unwrap()
        .iter()
        .zip(coordinates.as_array().unwrap())
        .enumerate()
    {
        let frac = frac.as_array().unwrap();
        let element = element.as_str().unwrap();
        lines.push(format!(
            "{element}{index} {element} {} {} {}",
            frac[0], frac[1], frac[2]
        ));
    }
    lines.join("\n") + "\n"
}

#[wasm_bindgen_test]
fn interpolation_matches_the_pymatgen_fixture() {
    let document: Value = serde_json::from_str(INTERPOLATE).expect("fixture");
    let case = &document["cases"][0];
    let start = cif(case, &case["start"]);
    let end = cif(case, &case["end"]);
    let frames = interpolate(
        &start,
        &end,
        case["images"].as_u64().unwrap() as u32,
        "cif",
        "{}",
    )
    .expect("interpolate");
    let frames: Value = serde_json::from_str(&frames).expect("json");
    let frames = frames.as_array().expect("frames");
    assert_eq!(frames.len(), case["frames"].as_array().unwrap().len());
    for (frame, expected) in frames.iter().zip(case["frames"].as_array().unwrap()) {
        let sites = frame["structure"]["sites"].as_array().unwrap();
        for (site, expected) in sites.iter().zip(expected.as_array().unwrap()) {
            for (actual, target) in site["frac"]
                .as_array()
                .unwrap()
                .iter()
                .zip(expected.as_array().unwrap())
            {
                let mut delta = actual.as_f64().unwrap() - target.as_f64().unwrap();
                delta -= delta.round();
                assert!(delta.abs() <= 1e-12);
            }
        }
    }
}

#[wasm_bindgen_test]
fn edit_structure_applies_species_and_moves() {
    let replaced = edit_structure(
        SILICON,
        "cif",
        "{\"species\":{\"Si\":\"Ge\"},\"fraction\":0.5,\"seed\":3}",
    )
    .expect("species");
    let replaced: Value = serde_json::from_str(&replaced).expect("json");
    let mut elements = replaced["structure"]["sites"]
        .as_array()
        .unwrap()
        .iter()
        .map(|site| site["element"].as_str().unwrap())
        .collect::<Vec<_>>();
    elements.sort_unstable();
    assert_eq!(elements, vec!["Ge", "Si"]);
    let moved =
        edit_structure(SILICON, "cif", "{\"move_sites\":[[1,[0.4,0.3,0.2]]]}").expect("move");
    let moved: Value = serde_json::from_str(&moved).expect("json");
    assert_eq!(
        moved["structure"]["sites"][1]["frac"],
        serde_json::json!([0.4, 0.3, 0.2])
    );
    let added = edit_structure(SILICON, "cif", "{\"add\":[[\"C\",[0.1,0.1,0.1]]]}").expect("add");
    let added: Value = serde_json::from_str(&added).expect("json");
    assert_eq!(
        added["structure"]["sites"].as_array().map(Vec::len),
        Some(3)
    );
}

#[wasm_bindgen_test]
fn deform_reaches_the_target_volume() {
    let deformed = deform(SILICON, "cif", "{\"volume\":200}").expect("deform");
    let deformed: Value = serde_json::from_str(&deformed).expect("json");
    let lattice = deformed["structure"]["lattice"].as_array().unwrap();
    let rows = lattice
        .iter()
        .map(|row| {
            let row = row.as_array().unwrap();
            [
                row[0].as_f64().unwrap(),
                row[1].as_f64().unwrap(),
                row[2].as_f64().unwrap(),
            ]
        })
        .collect::<Vec<_>>();
    let volume = rows[0][0] * (rows[1][1] * rows[2][2] - rows[1][2] * rows[2][1])
        - rows[0][1] * (rows[1][0] * rows[2][2] - rows[1][2] * rows[2][0])
        + rows[0][2] * (rows[1][0] * rows[2][1] - rows[1][1] * rows[2][0]);
    assert!((volume - 200.0).abs() <= 1e-9, "volume {volume}");
}

#[wasm_bindgen_test]
fn rattle_is_deterministic() {
    let first = rattle(SILICON, "cif", "{\"amplitude\":0.02,\"seed\":11}").expect("rattle");
    let second = rattle(SILICON, "cif", "{\"amplitude\":0.02,\"seed\":11}").expect("rattle");
    assert_eq!(first, second);
}
