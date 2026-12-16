//! Detailed-balance GCMC contract on HKUST-1 (Task 23.2.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_io::read_structure;
use xtalforge_mof::{GcmcOptions, gcmc_isotherm, henry_screening};

fn hkust() -> xtalforge_core::Structure {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("corpus").is_dir())
        .expect("repository root");
    let path: PathBuf = root.join("tests/corpus/prepared/HKUST-1.cif");
    let text = std::fs::read_to_string(&path).unwrap();
    read_structure(&text, "cif").unwrap()
}

fn options(steps: usize) -> GcmcOptions {
    GcmcOptions {
        temperature: 298.0,
        pressures: vec![1.0, 10.0],
        steps,
        seed: 7,
    }
}

#[test]
fn the_isotherm_responds_to_pressure_with_block_errors() {
    let structure = hkust();
    let isotherm = gcmc_isotherm(&structure, "CH4", &options(8_000)).unwrap();
    assert_eq!(isotherm.points.len(), 2);
    let low = &isotherm.points[0];
    let high = &isotherm.points[1];
    assert_eq!(low.pressure, 1.0);
    assert_eq!(high.pressure, 10.0);
    // A detailed-balance isotherm grows with the fugacity; the old heuristic
    // was nearly pressure independent (0.15 molecules/cell at every point).
    assert!(
        high.loading > 2.0 * low.loading,
        "loading did not respond: {:.3} -> {:.3}",
        low.loading,
        high.loading
    );
    for point in &isotherm.points {
        assert!(point.loading > 0.0);
        assert!(point.loading < 100.0);
        assert!(point.loading_error > 0.0);
        assert!(point.loading_error < point.loading);
        assert!(point.loading_mol_per_kg > 0.0);
        assert!(point.loading_cm3_stp_per_g > 0.0);
        assert!(point.mean_energy_error > 0.0);
        assert!(point.mean_energy_error < -point.mean_energy);
        assert!((point.heat_of_adsorption + point.mean_energy).abs() < 1e-12);
        assert!(point.heat_of_adsorption > 0.0);
        assert!(point.acceptance > 0.05 && point.acceptance < 1.0);
    }
}

#[test]
fn the_isotherm_is_deterministic_for_a_seed() {
    let structure = hkust();
    let first = gcmc_isotherm(&structure, "CH4", &options(2_000)).unwrap();
    let second = gcmc_isotherm(&structure, "CH4", &options(2_000)).unwrap();
    assert_eq!(first, second);
}

#[test]
fn the_screening_estimator_stays_available_under_its_own_name() {
    let structure = hkust();
    let screening = henry_screening(&structure, "CH4", &options(500)).unwrap();
    assert_eq!(screening.points.len(), 2);
    assert!(
        screening
            .points
            .iter()
            .all(|point| point.loading.is_finite())
    );
}

#[test]
fn invalid_options_are_rejected() {
    let structure = hkust();
    let empty = GcmcOptions {
        pressures: Vec::new(),
        ..options(100)
    };
    assert!(gcmc_isotherm(&structure, "CH4", &empty).is_err());
    let zero = GcmcOptions {
        pressures: vec![0.0],
        ..options(100)
    };
    assert!(gcmc_isotherm(&structure, "CH4", &zero).is_err());
    let cold = GcmcOptions {
        temperature: -1.0,
        ..options(100)
    };
    assert!(gcmc_isotherm(&structure, "CH4", &cold).is_err());
}
