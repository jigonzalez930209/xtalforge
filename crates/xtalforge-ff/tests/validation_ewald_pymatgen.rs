//! Ewald energies against pymatgen (Task 24.7.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_ff::charges::{EwaldOptions, ewald_energy_forces};
use xtalforge_io::read_structure;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn ewald_energies_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/ewald.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("energy_relative").unwrap();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_structure(&text, "cif").unwrap();
        let charges = case["charges"].as_object().unwrap();
        let values = structure
            .p1()
            .unwrap()
            .atoms
            .iter()
            .map(|atom| {
                charges
                    .get(&atom.element)
                    .map(|value| value.as_f64().unwrap())
                    .unwrap_or(0.0)
            })
            .collect::<Vec<_>>();
        let energy = ewald_energy_forces(
            &structure,
            &values,
            &EwaldOptions {
                accuracy: 1e-10,
                cutoff: 15.0,
                dielectric: 1.0,
            },
        )
        .unwrap()
        .energy;
        let expected = case["energy_ev"].as_f64().unwrap();
        let relative = ((energy - expected) / expected).abs();
        worst = worst.max(relative);
        let _ = record(Measurement::new(
            "ff_charges",
            file,
            "L2",
            "pymatgen 2026.10.24 EwaldSummation",
            "energy_relative",
            relative,
            tolerance,
        ));
        assert!(
            relative <= tolerance,
            "{file}: {energy} vs {expected}, {relative}"
        );
    }
    assert!(worst <= tolerance);
}
