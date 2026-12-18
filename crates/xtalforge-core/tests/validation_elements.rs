//! Element table against mendeleev (Task 24.2.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::elements::{element_by_symbol, element_info};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn masses_and_radii_match_mendeleev() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/elements.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    assert_eq!(reference.cases.len(), 118);
    let mass_tolerance = reference.tolerance("mass_exact").unwrap();
    let radius_tolerance = reference.tolerance("radius_A").unwrap().max(1e-6);
    let mut failures = Vec::new();
    let mut vdw_deviations = Vec::new();
    for case in &reference.cases {
        let symbol = case["symbol"].as_str().unwrap();
        let element = element_info(symbol).unwrap();
        let expected_mass = case["mass"].as_f64().unwrap();
        let mass_error = (element.mass - expected_mass).abs();
        let _ = record(Measurement::new(
            "element_info",
            symbol,
            "L2",
            "mendeleev 1.3.0",
            "mass_absolute",
            mass_error,
            mass_tolerance,
        ));
        let superheavy = element.z >= 104;
        if mass_error > mass_tolerance && !superheavy {
            failures.push(format!(
                "{symbol}: mass {} vs {expected_mass}",
                element.mass
            ));
        }
        if let Some(expected) = case["pyykko_single"].as_f64() {
            match element.pyykko_single {
                Some(actual) if (actual - expected).abs() <= radius_tolerance => {}
                other => failures.push(format!("{symbol}: pyykko single {other:?} vs {expected}")),
            }
        }
        if let Some(expected) = case["vdw_bondi"].as_f64() {
            let error = (element.vdw_radius - expected).abs();
            if error > 1e-6 {
                vdw_deviations.push(format!(
                    "{symbol}: {} vs Bondi {expected}",
                    element.vdw_radius
                ));
            }
        }
        let same_symbol = element_by_symbol(symbol).unwrap().symbol == symbol;
        if !same_symbol {
            failures.push(format!("{symbol}: lookup mismatch"));
        }
    }
    assert!(
        failures.is_empty(),
        "{} element differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(
        vdw_deviations.len() <= 2,
        "{} vdW deviations (expected Li and Br, listed in the algorithm page):\n{}",
        vdw_deviations.len(),
        vdw_deviations.join("\n")
    );
}
