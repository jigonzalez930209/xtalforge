//! WASM integration tests for the MOF platform exports.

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
    mof_charge_balance, mof_check, mof_deconstruct, mof_disorder, mof_energy_grid, mof_forcefield,
    mof_guests, mof_pores, mof_solvent_remove,
};

const SI_CIF: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const MOF5_CIF: &str = include_str!("../../../tests/corpus/prepared/MOF-5.cif");

#[wasm_bindgen_test]
fn mof_check_and_pores_return_json() {
    let check = mof_check(SI_CIF, "cif").expect("check");
    let check: Value = serde_json::from_str(&check).expect("json");
    assert!(check["findings"].is_array());
    let pores = mof_pores(SI_CIF, "cif", "{\"spacing\":1.5}").expect("pores");
    let pores: Value = serde_json::from_str(&pores).expect("json");
    assert!(pores["descriptors"]["lcd"].is_number());
}

#[wasm_bindgen_test]
fn mof_guests_and_deconstruction_exports() {
    let guests = mof_guests().expect("guests");
    let guests: Value = serde_json::from_str(&guests).expect("json");
    assert!(guests.as_array().is_some_and(|list| list.len() >= 5));
    let units = mof_deconstruct(SI_CIF, "cif").expect("deconstruct");
    let units: Value = serde_json::from_str(&units).expect("json");
    assert!(units["units"].is_array());
}

#[wasm_bindgen_test]
fn mof_forcefield_and_grid_exports() {
    let field = mof_forcefield(SI_CIF, "cif").expect("force field");
    let field: Value = serde_json::from_str(&field).expect("json");
    assert!(field["hosts"].is_array());
    assert!(field["guests"]["CO2"].is_object());
    let grid = mof_energy_grid(SI_CIF, "cif", "{\"spacing\":2.0}").expect("grid");
    let grid: Value = serde_json::from_str(&grid).expect("json");
    assert!(grid["shape"].is_array());
    assert!(grid["maximum"].as_f64().unwrap_or(0.0) >= grid["minimum"].as_f64().unwrap_or(1.0));
}

#[wasm_bindgen_test]
fn mof_cleaning_disorder_and_charge_balance_exports() {
    let balance = mof_charge_balance(MOF5_CIF, "cif").expect("balance");
    let balance: Value = serde_json::from_str(&balance).expect("json");
    assert_eq!(balance["metals"][0]["element"], "Zn");
    let resolved = mof_disorder(MOF5_CIF, "cif").expect("disorder");
    let resolved: Value = serde_json::from_str(&resolved).expect("json");
    assert!(resolved["structure"]["sites"].is_array());
    let cleaned = mof_solvent_remove(MOF5_CIF, "cif", "{}").expect("solvent");
    let cleaned: Value = serde_json::from_str(&cleaned).expect("json");
    assert!(cleaned["structure"]["sites"].is_array());
}
