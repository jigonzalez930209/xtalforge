//! WASM force-field tests (Task 4.12.2).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use wasm_bindgen::JsCast;
use wasm_bindgen_test::*;
use xtalforge_wasm::{
    ff_charges_info, ff_energy, ff_ir_info, ff_optimize_info, ff_optimize_text, ff_prepare_info,
    ff_selection_rules_info, ff_thermo_info, ff_types_info, ff_vibrations_info,
    raman_powder_average_info,
};

const SI_CIF: &str = include_str!("../../../tests/corpus/simple/Si.cif");
const NACL_CIF: &str = include_str!("../../../tests/corpus/simple/NaCl.cif");

fn property(value: &wasm_bindgen::JsValue, name: &str) -> wasm_bindgen::JsValue {
    js_sys::Reflect::get(value, &wasm_bindgen::JsValue::from_str(name)).expect("property")
}

#[wasm_bindgen_test]
fn force_field_exports() {
    let energy = ff_energy(SI_CIF, None).expect("energy");
    assert!(energy.is_finite());
    let types = ff_types_info(SI_CIF).expect("types");
    assert!(types.length() > 0);
    let vibrations = ff_vibrations_info(SI_CIF, 0.005, None).expect("vibrations");
    let frequencies = property(&vibrations, "frequencies");
    let frequencies: js_sys::Array = frequencies.unchecked_into();
    assert_eq!(frequencies.length(), 24);
    let ir = ff_ir_info(SI_CIF, 10.0, None).expect("ir");
    assert!(property(&ir, "peaks").is_object());
    let thermo = ff_thermo_info(SI_CIF, 300.0, 1.0, None).expect("thermo");
    assert!(
        property(&thermo, "gibbs")
            .as_f64()
            .unwrap_or(f64::NAN)
            .is_finite()
    );
    let optimized = ff_optimize_info(SI_CIF, "fire", 2, 0.05, false, None).expect("optimize");
    assert!(
        property(&optimized, "energy")
            .as_f64()
            .unwrap_or(f64::NAN)
            .is_finite()
    );
    let minimized = ff_optimize_text(SI_CIF, "fire", 2, 0.05, false, None).expect("optimize text");
    assert!(minimized.contains("data_"));
    let raman = raman_powder_average_info("[[[1.0,0.0,0.0],[0.0,1.0,0.0],[0.0,0.0,1.0]]]")
        .expect("Raman powder average");
    let raman: js_sys::Array = raman.unchecked_into();
    assert!(raman.get(0).as_f64().unwrap_or(0.0) > 0.0);
    for method in ["qeq", "eqeq", "eeq"] {
        let charges = ff_charges_info(NACL_CIF, method, 0.0).expect("charges");
        assert!(property(&charges, "total").as_f64().unwrap_or(1.0).abs() < 1e-6);
        let atoms: js_sys::Array = property(&charges, "per_atom").unchecked_into();
        assert!(atoms.length() >= 2, "{method}");
    }
    assert!(ff_charges_info(NACL_CIF, "bad", 0.0).is_err());
    assert!(ff_energy("not a structure", None).is_err());
}

const WATER_XYZ: &str = include_str!("../../../tests/materials/molecules/water.xyz");

#[wasm_bindgen_test]
fn gfn_calculator_selection() {
    for (engine, expected) in [
        ("gfn0", -118.825_828_784_287_5),
        ("gfn1", -156.967_068_728_123_76),
        ("gfn2", -137.967_382_580_373_62),
    ] {
        let energy = ff_energy(WATER_XYZ, Some(engine.to_owned())).expect("GFN energy");
        assert!(
            (energy - expected).abs() <= 1e-9 * expected.abs(),
            "{engine}: {energy} != {expected}"
        );
    }
    assert!(ff_energy(WATER_XYZ, Some("unknown".to_owned())).is_err());
    assert!(
        ff_energy(
            include_str!("../../../tests/corpus/simple/Si.cif"),
            Some("gfn2".to_owned())
        )
        .is_err()
    );
    let optimized = ff_optimize_info(WATER_XYZ, "fire", 1, 0.5, false, Some("gfn2".to_owned()))
        .expect("GFN2 optimize");
    assert!(
        property(&optimized, "energy")
            .as_f64()
            .is_some_and(|value| value.is_finite())
    );
    let handle = xtalforge_wasm::Structure::from_text(WATER_XYZ, "xyz").expect("handle");
    let object_energy = handle
        .ff_energy(Some("gfn2".to_owned()))
        .expect("object GFN2 energy");
    assert!((object_energy + 137.967_382_580_373_62).abs() <= 1e-7);
}

#[wasm_bindgen_test]
fn selection_rules_export() {
    let water = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n";
    let rules = ff_selection_rules_info(water, 0.1, None).expect("selection rules");
    assert_eq!(
        property(&rules, "point_group").as_string(),
        Some("C2v".to_owned())
    );
    assert_eq!(property(&rules, "ir_active").as_f64(), Some(3.0));
    assert_eq!(property(&rules, "raman_active").as_f64(), Some(3.0));
    assert_eq!(property(&rules, "mutual_exclusion").as_bool(), Some(false));
    let activities = property(&rules, "activities");
    let activities: js_sys::Array = activities.unchecked_into();
    assert_eq!(activities.length(), 3);
}

#[wasm_bindgen_test]
fn prepare_export_reports_the_energy() {
    let prepared = ff_prepare_info(
        SI_CIF, true, true, false, false, None, None, None, None, None, None, None,
    )
    .expect("prepare");
    assert!(
        property(&prepared, "energy")
            .as_f64()
            .unwrap_or(f64::NAN)
            .is_finite()
    );
}
