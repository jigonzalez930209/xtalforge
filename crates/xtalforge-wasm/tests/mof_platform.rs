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
    mof_charge_balance, mof_check, mof_deconstruct, mof_defects, mof_descriptors, mof_disorder,
    mof_energy_grid, mof_forcefield, mof_functionalize, mof_gcmc, mof_guests, mof_interpenetrate,
    mof_mixed, mof_mofid, mof_open_metal_sites, mof_pores, mof_raspa, mof_solvent_remove,
    mof_stack_layers, mof_widom,
};

const SI_CIF: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const MOF5_CIF: &str = include_str!("../../../tests/corpus/prepared/MOF-5.cif");
const ADATOQ_CIF: &str = include_str!("../../../tests/external/core_mof/ADATOQ_clean_pacman.cif");

#[wasm_bindgen_test]
fn mof_check_and_pores_return_json() {
    let check = mof_check(SI_CIF, "cif").expect("check");
    let check: Value = serde_json::from_str(&check).expect("json");
    assert!(check["findings"].is_array());
    let pores = mof_pores(SI_CIF, "cif", "{\"spacing\":1.5}").expect("pores");
    let pores: Value = serde_json::from_str(&pores).expect("json");
    assert!(pores["descriptors"]["lcd"].is_number());
    assert_eq!(
        pores["descriptors"]["pld"],
        pores["descriptors"]["pld_voxel"]
    );
    for field in ["di", "df", "dif"] {
        assert!(pores["descriptors"][field].is_number(), "missing {field}");
    }
    for field in [
        "mc_asa_m2_g",
        "mc_asa_m2_cm3",
        "mc_accessible_volume",
        "mc_void_fraction",
        "mc_probe_occupiable_volume",
        "mc_pov_per_mass",
    ] {
        assert!(pores["descriptors"][field].is_number(), "missing {field}");
    }
    assert!(
        (0..=3).contains(
            &pores["descriptors"]["zeo_channel_dimension"]
                .as_u64()
                .expect("zeo channel dimension")
        )
    );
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

#[wasm_bindgen_test]
fn mof_identity_and_adsorption_exports() {
    let open = mof_open_metal_sites(MOF5_CIF, "cif", "{}").expect("open sites");
    let open: Value = serde_json::from_str(&open).expect("json");
    assert!(open.is_array());
    let core = mof_open_metal_sites(ADATOQ_CIF, "cif", "{\"criterion\":\"core\"}")
        .expect("core open sites");
    let core: Value = serde_json::from_str(&core).expect("json");
    assert!(
        core.as_array()
            .is_some_and(|sites| sites.iter().any(|site| site["element"] == "Ag"))
    );

    let identity = mof_mofid(SI_CIF, "cif").expect("mofid");
    let identity: Value = serde_json::from_str(&identity).expect("json");
    assert!(
        identity["mofid"]
            .as_str()
            .is_some_and(|text| text.starts_with("MOFid:"))
    );

    let descriptors = mof_descriptors(MOF5_CIF, "cif").expect("descriptors");
    let descriptors: Value = serde_json::from_str(&descriptors).expect("json");
    assert_eq!(descriptors["n_atoms"], 106);

    let widom = mof_widom(SI_CIF, "cif", "{\"samples\":20}").expect("widom");
    let widom: Value = serde_json::from_str(&widom).expect("json");
    assert!(widom["henry"].as_f64().is_some_and(f64::is_finite));

    let gcmc = mof_gcmc(SI_CIF, "cif", "{\"steps\":10,\"pressures\":[1.0]}").expect("gcmc");
    let gcmc: Value = serde_json::from_str(&gcmc).expect("json");
    assert_eq!(gcmc["points"].as_array().map(Vec::len), Some(1));

    let raspa = mof_raspa(SI_CIF, "cif", "{}").expect("raspa");
    let raspa: Value = serde_json::from_str(&raspa).expect("json");
    assert!(
        raspa["simulation_input"]
            .as_str()
            .is_some_and(|text| text.contains("MonteCarlo"))
    );
}

#[wasm_bindgen_test]
fn mof_modification_exports() {
    let functionalized =
        mof_functionalize(MOF5_CIF, "cif", "{\"group\":\"amino\",\"fraction\":0.1}")
            .expect("functionalize");
    let functionalized: Value = serde_json::from_str(&functionalized).expect("json");
    assert_eq!(
        functionalized["structure"]["sites"]
            .as_array()
            .map(Vec::len),
        Some(106)
    );

    let defects = mof_defects(MOF5_CIF, "cif", "{}").expect("defects");
    let defects: Value = serde_json::from_str(&defects).expect("json");
    assert_eq!(defects["removed_linkers"], 0);

    let stacked = mof_stack_layers(MOF5_CIF, "cif", "{\"layers\":2}").expect("stack");
    let stacked: Value = serde_json::from_str(&stacked).expect("json");
    assert_eq!(
        stacked["structure"]["sites"].as_array().map(Vec::len),
        Some(212)
    );

    let mixed = mof_mixed(
        MOF5_CIF,
        "cif",
        "{\"map\":{\"Zn\":\"Co\"},\"ordered\":true}",
    )
    .expect("mixed");
    let mixed: Value = serde_json::from_str(&mixed).expect("json");
    assert!(
        mixed["structure"]["sites"]
            .as_array()
            .is_some_and(|sites| sites.iter().any(|site| site["element"] == "Co"))
    );
}

#[wasm_bindgen_test]
fn mof_interpenetration_export() {
    let interpenetrated =
        mof_interpenetrate(MOF5_CIF, "cif", "{\"folds\":2}").expect("interpenetrate");
    let interpenetrated: Value = serde_json::from_str(&interpenetrated).expect("json");
    assert_eq!(
        interpenetrated["structure"]["sites"]
            .as_array()
            .map(Vec::len),
        Some(212)
    );
}
