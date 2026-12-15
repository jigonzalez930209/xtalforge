//! WASM limit-boundary tests across every profile and budget (Task 24.14.5).

#![cfg(target_arch = "wasm32")]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use wasm_bindgen::JsValue;
use wasm_bindgen_test::*;
use xtalforge_wasm::{limits_bounds, limits_check};

fn property(value: &JsValue, name: &str) -> JsValue {
    js_sys::Reflect::get(value, &JsValue::from_str(name)).expect("property must exist")
}

#[wasm_bindgen_test]
fn limits_boundaries_cover_every_profile_and_budget() {
    let profiles = ["standard", "generous", "warn_only", "huge"];
    let budgets = [
        "drawn",
        "supercell",
        "grid",
        "carbon",
        "nanotube",
        "graphene",
        "phonons",
        "hessian",
    ];
    for profile in profiles {
        for budget in budgets {
            let bounds = limits_bounds(profile, budget).expect("bounds");
            let soft = bounds.get(0).as_f64().expect("soft bound");
            assert!(soft > 0.0);
            let ok = limits_check(profile, budget, soft).expect("soft");
            assert_eq!(
                property(&ok, "level").as_string().as_deref(),
                Some("ok"),
                "{profile}/{budget} at soft"
            );
            let warn = limits_check(profile, budget, soft + 1.0).expect("warn");
            assert_eq!(
                property(&warn, "level").as_string().as_deref(),
                Some("warn"),
                "{profile}/{budget} above soft"
            );
            let hard = bounds.get(1);
            if hard.is_null() {
                let never = limits_check(profile, budget, 2.0_f64.powi(63)).expect("warn only");
                assert_eq!(
                    property(&never, "level").as_string().as_deref(),
                    Some("warn")
                );
            } else {
                let hard = hard.as_f64().expect("hard bound");
                let at_hard = limits_check(profile, budget, hard).expect("hard");
                assert_eq!(
                    property(&at_hard, "level").as_string().as_deref(),
                    Some("warn")
                );
                let above = limits_check(profile, budget, hard + 1.0).expect("above hard");
                assert_eq!(
                    property(&above, "level").as_string().as_deref(),
                    Some("refuse")
                );
                assert!(property(&above, "refused").as_bool().unwrap_or(false));
            }
        }
    }
    assert!(limits_bounds("standard", "nope").is_err());
    assert!(limits_check("standard", "nope", 1.0).is_err());
}
