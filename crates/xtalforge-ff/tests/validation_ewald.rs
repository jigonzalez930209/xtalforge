//! Ewald against analytic Madelung constants (Task 24.7.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::Path;
use xtalforge_ff::charges::{EwaldOptions, ewald_energy_forces};
use xtalforge_io::read_structure;
use xtalforge_testkit::{Measurement, record};

const COULOMB: f64 = 14.399_645_478_6;

fn structure(name: &str) -> xtalforge_core::Structure {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("corpus").is_dir())
        .unwrap();
    let corpus = root.join(format!("tests/corpus/simple/{name}.cif"));
    let path = if corpus.is_file() {
        corpus
    } else {
        root.join(format!("tests/materials/{}.cif", name.to_lowercase()))
    };
    let text = std::fs::read_to_string(&path).unwrap();
    read_structure(&text, "cif").unwrap()
}

fn charges(structure: &xtalforge_core::Structure, positive: &str) -> Vec<f64> {
    structure
        .p1()
        .unwrap()
        .atoms
        .iter()
        .map(|atom| if atom.element == positive { 1.0 } else { -1.0 })
        .collect()
}

fn check(cif: &str, positive: &str, madelung: f64, nearest: f64, tolerance: f64) {
    let structure = structure(cif);
    let charges = charges(&structure, positive);
    let result = ewald_energy_forces(&structure, &charges, &EwaldOptions::default()).unwrap();
    let lattice = structure.lattice().parameters();
    let r0 = nearest * lattice[0];
    let pairs = charges.iter().filter(|charge| **charge > 0.0).count() as f64;
    let expected = -madelung * COULOMB * pairs / r0;
    let relative = ((result.energy - expected) / expected).abs();
    let _ = record(Measurement::new(
        "ff_charges",
        cif,
        "L1",
        format!("Madelung {madelung}"),
        "energy_relative",
        relative,
        tolerance,
    ));
    assert!(
        relative < tolerance,
        "{cif}: energy {} expected {expected} relative {relative:.3e}",
        result.energy
    );
}

#[test]
fn ionic_crystals_match_the_analytic_madelung_constants() {
    check("NaCl", "Na", 1.747_564_8, 0.5, 1e-4);
    check("CsCl", "Cs", 1.762_675, 3.0_f64.sqrt() / 2.0, 1e-4);
    check("ZnS", "Zn", 1.638_055, 3.0_f64.sqrt() / 4.0, 1e-4);
}

#[test]
fn the_energy_is_independent_of_the_ewald_split() {
    let structure = structure("NaCl");
    let charges = charges(&structure, "Na");
    let first = ewald_energy_forces(&structure, &charges, &EwaldOptions::default())
        .unwrap()
        .energy;
    for (cutoff, accuracy) in [(8.0, 1e-8), (15.0, 1e-8), (10.0, 1e-10)] {
        let result = ewald_energy_forces(
            &structure,
            &charges,
            &EwaldOptions {
                cutoff,
                accuracy,
                dielectric: 1.0,
            },
        )
        .unwrap()
        .energy;
        let relative = ((result - first) / first).abs();
        let _ = record(Measurement::new(
            "ff_charges",
            "NaCl split",
            "L1",
            "Ewald splitting independence",
            "energy_relative",
            relative,
            1e-6,
        ));
        assert!(
            relative < 1e-6,
            "cutoff {cutoff} accuracy {accuracy}: {relative:.3e}"
        );
    }
}
