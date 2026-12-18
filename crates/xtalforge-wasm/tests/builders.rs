//! WASM builder text integration tests, run with `wasm-pack test --node`.

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use wasm_bindgen_test::*;
use xtalforge_wasm::{
    build_c20_text, build_c60_text, build_carbon_text, build_graphene_text, build_nanotube_text,
    build_polymer_text, build_ribbon_text, build_schwarzite_text, build_twist_text, build_ztc_text,
    hydrogens_text,
};

/// Methanol, with one hydroxyl group.
const METHANOL_XYZ: &str = "3
methanol
C 0.0 0.0 0.0
O 1.43 0.0 0.0
H 1.90 0.0 0.0
";

#[wasm_bindgen_test]
fn builder_text_variants_return_cif() {
    let ribbon = build_ribbon_text(4, 4, 12.0).expect("ribbon text");
    assert!(ribbon.starts_with("data_"));
    let ribbon_structure = xtalforge::io::read_cif(&ribbon).expect("ribbon cif");
    assert_eq!(ribbon_structure.sites().len(), 32);
    let twist = build_twist_text(1, 1, 21.786789, 2).expect("twist text");
    let twist_structure = xtalforge::io::read_cif(&twist).expect("twist cif");
    assert_eq!(twist_structure.sites().len(), 28);
    let ztc = build_ztc_text(8, 12.0, 0.0).expect("ztc text");
    let ztc_structure = xtalforge::io::read_cif(&ztc).expect("ztc cif");
    assert!(!ztc_structure.sites().is_empty());
    let schwarzite = build_schwarzite_text(8, 12.0, 0.0).expect("schwarzite text");
    let schwarzite_structure = xtalforge::io::read_cif(&schwarzite).expect("schwarzite cif");
    assert!(!schwarzite_structure.sites().is_empty());
    let c20 = build_c20_text().expect("c20 text");
    let c20_structure = xtalforge::io::read_cif(&c20).expect("c20 cif");
    assert_eq!(c20_structure.sites().len(), 20);
    let c60 = build_c60_text().expect("c60 text");
    let c60_structure = xtalforge::io::read_cif(&c60).expect("c60 cif");
    assert_eq!(c60_structure.sites().len(), 60);
    let graphene = build_graphene_text(2, 2, 1, 3.35, 15.0).expect("graphene text");
    let graphene_structure = xtalforge::io::read_cif(&graphene).expect("graphene cif");
    assert_eq!(graphene_structure.sites().len(), 8);
    let nanotube = build_nanotube_text(5, 5, 2, 10.0).expect("nanotube text");
    let nanotube_structure = xtalforge::io::read_cif(&nanotube).expect("nanotube cif");
    assert!(!nanotube_structure.sites().is_empty());
    let carbon = build_carbon_text("dia", 1, 2.0, 7).expect("carbon text");
    let carbon_structure = xtalforge::io::read_cif(&carbon).expect("carbon cif");
    assert!(!carbon_structure.sites().is_empty());
}

#[wasm_bindgen_test]
fn builder_polymer_and_hydrogens_return_cif() {
    let polymer = build_polymer_text("CC", 10, 1.0).expect("polymer text");
    assert!(polymer.starts_with("data_"));
    let structure = xtalforge::io::read_cif(&polymer).expect("polymer cif");
    assert_eq!(structure.sites().len(), 20);
    let density = structure.density().expect("density");
    assert!((density - 1.0).abs() <= 0.01, "density {density}");
    let filled = hydrogens_text(METHANOL_XYZ, 1.0).expect("hydrogens text");
    assert!(filled.starts_with("data_"));
    assert!(filled.contains("H"));
}
