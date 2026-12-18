//! WASM integration tests for the Phase 9 exports.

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
    adsorption_sites, convex_hull, coordination, deform, elastic_tensor, eos_fit, interstitials,
    lattice_matches, match_structures, multicomponent_sqs, optimal_supercell, place_molecule,
    radial_distribution, slab_terminations, special_quasirandom, stack_slabs, substitutions,
    unique_miller_indices, vacancies, voronoi, wulff,
};

const SI_CIF: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const MG_CIF: &str = include_str!("../../../tests/materials/mg.cif");
const ZNO_CIF: &str = include_str!("../../../tests/materials/zno.cif");
const QUARTZ_CIF: &str = include_str!("../../../tests/materials/quartz.cif");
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
const METHANE: &str = "5
methane
C 0.000 0.000 0.000
H 0.629 0.629 0.629
H -0.629 -0.629 0.629
H -0.629 0.629 -0.629
H 0.629 -0.629 -0.629
";
const SLAB_CIF: &str = "data_slab
_cell_length_a 10
_cell_length_b 10
_cell_length_c 10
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
Pt1 Pt 0.1 0.1 0.6 1
Pt2 Pt 0.6 0.1 0.6 1
O1 O 0.1 0.1 0.3 1
";

#[wasm_bindgen_test]
fn matcher_accepts_a_structure_with_itself() {
    let text = match_structures(SI_CIF, SI_CIF, "cif", "{}").expect("match");
    let value: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(value["matched"], Value::Bool(true));
    assert!(value["rms"].as_f64().unwrap_or(1.0) < 1e-6);
}

#[wasm_bindgen_test]
fn deform_changes_the_cell_volume() {
    let text = deform(SI_CIF, "cif", "{\"volume\":200.0}").expect("deform");
    let value: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(value["schema_version"], Value::from(1));
    let matrix = value["structure"]["lattice"]
        .as_array()
        .expect("lattice matrix");
    assert_eq!(matrix.len(), 3);
}

#[wasm_bindgen_test]
fn optimal_supercell_returns_a_schema_document() {
    let text = optimal_supercell(SI_CIF, 8, "cif").expect("optimal supercell");
    let value: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(value["schema_version"], Value::from(1));
    let sites = value["structure"]["sites"].as_array().expect("sites");
    assert!(sites.len() > 8);
}

#[wasm_bindgen_test]
fn miller_and_voronoi_exports_return_json() {
    let indices = unique_miller_indices(SI_CIF, "cif", "{\"max_index\":1}").expect("miller");
    let indices: Value = serde_json::from_str(&indices).expect("json");
    assert_eq!(indices.as_array().map(Vec::len), Some(3));
    let hexagonal = unique_miller_indices(MG_CIF, "cif", r#"{"max_index":3,"symprec":0.01}"#)
        .expect("hexagonal miller");
    let hexagonal: Value = serde_json::from_str(&hexagonal).expect("json");
    let hexagonal = hexagonal.as_array().expect("miller array");
    assert_eq!(hexagonal.len(), 29);
    assert!(hexagonal.iter().any(|index| {
        index["hkl"] == serde_json::json!([1, 0, 0]) && index["multiplicity"] == 6
    }));
    assert!(
        !hexagonal
            .iter()
            .any(|index| index["hkl"] == serde_json::json!([0, 1, 0]))
    );
    let cells = voronoi(SI_CIF, "cif", 4.0).expect("voronoi");
    let cells: Value = serde_json::from_str(&cells).expect("json");
    assert_eq!(cells["cells"].as_array().map(Vec::len), Some(8));
}

#[wasm_bindgen_test]
fn special_quasirandom_exports() {
    let text = special_quasirandom(
        SQS_CIF,
        "cif",
        r#"{"supercell":[2,2,2],"seed":7,"cutoff":6.0,"iterations":200}"#,
    )
    .expect("sqs");
    let value: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(value["assignment"].as_array().map(Vec::len), Some(8));
    assert!(value["objective"].as_f64().unwrap_or(-1.0) >= 0.0);
    assert!(!value["shells"].as_array().expect("shells").is_empty());
}

#[wasm_bindgen_test]
fn eos_and_hull_exports() {
    let fit = eos_fit(
        r#"{"model":"birch","points":[[18.0,1.0],[19.0,0.4],[20.0,0.0],[21.0,0.5],[22.0,1.6]]}"#,
    )
    .expect("eos");
    let fit: Value = serde_json::from_str(&fit).expect("json");
    let v0 = fit["v0"].as_f64().expect("v0");
    assert!((18.0..22.0).contains(&v0));

    let hull = convex_hull(
        r#"[{"name":"A","composition":{"A":1.0},"energy":0.0},{"name":"B","composition":{"B":1.0},"energy":0.0},{"name":"AB","composition":{"A":1.0,"B":1.0},"energy":-1.0}]"#,
    )
    .expect("hull");
    let hull: Value = serde_json::from_str(&hull).expect("json");
    assert_eq!(hull["points"][2]["stable"], Value::Bool(true));
}

#[wasm_bindgen_test]
fn wulff_and_adsorption_exports() {
    let text = wulff(SI_CIF, "cif", r#"{"surfaces":[[1,0,0,1.0]]}"#).expect("wulff");
    let value: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(value["facets"].as_array().map(Vec::len), Some(1));
    assert_eq!(value["vertices"].as_array().map(Vec::len), Some(8));
    assert!(value["volume"].as_f64().unwrap_or(0.0) > 0.0);

    let sites = adsorption_sites(SLAB_CIF, "cif", 0.05).expect("sites");
    let sites: Value = serde_json::from_str(&sites).expect("json");
    let entries = sites.as_array().expect("sites");
    assert_eq!(entries.len(), 6);
    let top = entries.iter().filter(|site| site["kind"] == "top").count();
    let bridge = entries
        .iter()
        .filter(|site| site["kind"] == "bridge")
        .count();
    let hollow = entries
        .iter()
        .filter(|site| site["kind"] == "hollow")
        .count();
    assert_eq!((top, bridge, hollow), (2, 4, 0));
    assert!(
        entries
            .iter()
            .all(|site| (site["position"][2].as_f64().unwrap_or(0.0) - 8.0).abs() < 1e-9)
    );
}

#[wasm_bindgen_test]
fn coordination_crystalnn_reports_four_for_silicon() {
    let text = coordination(SI_CIF, "cif", 0, "crystalnn", 5.0, 0.1).expect("coordination");
    let value: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(value["number"], 4);
    assert_eq!(value["neighbors"].as_array().map(Vec::len), Some(4));

    let text =
        coordination(SI_CIF, "cif", 0, "crystalnn_exact", 7.0, 0.1).expect("exact coordination");
    let value: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(value["number"], 4);
    assert_eq!(value["neighbors"].as_array().map(Vec::len), Some(4));

    let text = coordination(SI_CIF, "cif", 0, "voronoi_exact", 7.0, 0.0).expect("exact Voronoi");
    let value: Value = serde_json::from_str(&text).expect("json");
    assert_eq!(value["number"], 16);
    assert_eq!(value["neighbors"].as_array().map(Vec::len), Some(16));
}

#[wasm_bindgen_test]
fn rdf_export_has_bins() {
    let rdf = radial_distribution(SI_CIF, "cif", 4.0, 0.05, 1).expect("rdf");
    let rdf: Value = serde_json::from_str(&rdf).expect("json");
    assert_eq!(rdf["r"].as_array().map(Vec::len), Some(80));
}

#[wasm_bindgen_test]
fn place_molecule_export() {
    let placed = place_molecule(SLAB_CIF, METHANE, "", "{\"site_index\":0,\"offset\":2.0}")
        .expect("place molecule");
    let value: Value = serde_json::from_str(&placed).expect("json");
    let sites = value["structure"]["sites"].as_array().expect("sites");
    assert_eq!(sites.len(), 8);
    assert!(sites.iter().any(|site| site["element"] == "C"));
    assert!(place_molecule(SLAB_CIF, METHANE, "", "{\"site_index\":99}").is_err());
}

#[wasm_bindgen_test]
fn lattice_matches_and_stack_slabs_exports() {
    let matches =
        lattice_matches(SLAB_CIF, SLAB_CIF, "cif", "{\"max_index\":1}").expect("lattice matches");
    let matches: Value = serde_json::from_str(&matches).expect("json");
    assert!(matches.as_array().is_some_and(|items| !items.is_empty()));

    let stacked = stack_slabs(SLAB_CIF, SLAB_CIF, "cif", "{\"gap\":2.0,\"vacuum\":15.0}")
        .expect("stack slabs");
    let stacked: Value = serde_json::from_str(&stacked).expect("json");
    assert_eq!(
        stacked["structure"]["sites"].as_array().map(Vec::len),
        Some(6)
    );
    let c = stacked["structure"]["lattice"][2][2]
        .as_f64()
        .expect("stacked c length");
    assert!((c - 23.0).abs() < 1e-9, "{c}");
}

#[wasm_bindgen_test]
fn defect_exports_run() {
    let vacancies = vacancies(SI_CIF, "cif", 8.0).expect("vacancies");
    let vacancies: Value = serde_json::from_str(&vacancies).expect("json");
    assert_eq!(vacancies["n_defects"], 1);
    let substitutions = substitutions(SI_CIF, "cif", "Ge", 8.0).expect("substitutions");
    let substitutions: Value = serde_json::from_str(&substitutions).expect("json");
    assert_eq!(substitutions["n_defects"], 1);
    let interstitials =
        interstitials(SI_CIF, "cif", "H", "{\"min_image\":8.0}").expect("interstitials");
    let interstitials: Value = serde_json::from_str(&interstitials).expect("json");
    assert_eq!(interstitials["n_defects"], 2);
}

#[wasm_bindgen_test]
fn slab_terminations_export() {
    let terms = slab_terminations(
        SI_CIF,
        "cif",
        "{\"h\":1,\"k\":0,\"l\":0,\"layers\":1,\"vacuum\":10.0}",
    )
    .expect("terminations");
    let terms: Value = serde_json::from_str(&terms).expect("json");
    assert_eq!(terms["n_terminations"], 4);
    assert_eq!(terms["terminations"].as_array().map(Vec::len), Some(4));
    let zno = slab_terminations(
        ZNO_CIF,
        "cif",
        r#"{"h":1,"k":1,"l":0,"layers":2,"vacuum":10.0}"#,
    )
    .expect("zno terminations");
    let zno: Value = serde_json::from_str(&zno).expect("json");
    assert_eq!(zno["n_terminations"], 1);
    let shift = zno["terminations"][0]["shift"].as_f64().expect("shift");
    assert!((shift - 0.5).abs() < 1e-3, "{shift}");
    let quartz = slab_terminations(
        QUARTZ_CIF,
        "cif",
        r#"{"h":1,"k":0,"l":0,"layers":4,"vacuum":10.0}"#,
    )
    .expect("quartz terminations");
    let quartz: Value = serde_json::from_str(&quartz).expect("json");
    assert_eq!(quartz["n_terminations"], 9);
}

#[wasm_bindgen_test]
fn elastic_tensor_export() {
    let tensor = elastic_tensor(SI_CIF, "cif", 0.005, None).expect("elastic tensor");
    let tensor: Value = serde_json::from_str(&tensor).expect("json");
    assert_eq!(tensor["stiffness"].as_array().map(Vec::len), Some(6));
    assert!(tensor["universal_anisotropy"].as_f64().is_some());
    assert_eq!(tensor["born_stability"]["stable"], true);
    let full = elastic_tensor(
        SI_CIF,
        "cif",
        0.005,
        Some("{\"symmetry_reduce\":false}".to_owned()),
    )
    .expect("full elastic tensor");
    let full: Value = serde_json::from_str(&full).expect("json");
    assert_eq!(full["evaluations"], 12);
    assert_eq!(tensor["evaluations"], 4);
}

const MULTI_SQS_CIF: &str = "data_multi_sqs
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
Na1 Na 0 0 0 0.5
K1 K 0 0 0 0.5
Cl1 Cl 0.5 0.5 0.5 0.5
Br1 Br 0.5 0.5 0.5 0.5
";

#[wasm_bindgen_test]
fn multicomponent_sqs_exports() {
    let options = r#"{"supercell":[2,1,1],"seed":17,"cutoff":4.5,"iterations":200,"max_order":3}"#;
    let first = multicomponent_sqs(MULTI_SQS_CIF, "cif", options).expect("multi sqs");
    let second = multicomponent_sqs(MULTI_SQS_CIF, "cif", options).expect("multi sqs");
    assert_eq!(first, second);
    let value: Value = serde_json::from_str(&first).expect("json");
    assert_eq!(value["assignment"].as_array().map(Vec::len), Some(4));
    assert_eq!(value["species"].as_array().map(Vec::len), Some(4));
    assert!(
        value["pair_shells"]
            .as_array()
            .is_some_and(|items| !items.is_empty())
    );
    assert!(value["objective"].as_f64().unwrap_or(-1.0) >= 0.0);
}
