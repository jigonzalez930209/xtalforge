//! Structure writer/reader round trips (Task 24.2.4, L0).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::Structure;
use xtalforge_io::{read_structure, write_structure};
use xtalforge_testkit::structure::{
    PeriodicAtom, PeriodicStructure, StructureTolerance, compare_structures,
};
use xtalforge_testkit::{Measurement, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("corpus").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn periodic(structure: &Structure) -> PeriodicStructure {
    let p1 = structure.p1().unwrap();
    PeriodicStructure::new(
        p1.lattice.matrix(),
        p1.atoms
            .iter()
            .map(|atom| PeriodicAtom::new(atom.element.clone(), atom.frac))
            .collect(),
    )
    .unwrap()
}

#[test]
fn cif_and_poscar_round_trip_the_corpus() {
    let repository = root();
    let tolerance = StructureTolerance {
        lattice: 1e-9,
        position: 1e-5,
    };
    let mut failures = Vec::new();
    for name in [
        "Si.cif",
        "NaCl.cif",
        "TiO2.cif",
        "quartz.cif",
        "Al2O3.cif",
        "CaF2.cif",
    ] {
        let text =
            std::fs::read_to_string(repository.join("tests/corpus/simple").join(name)).unwrap();
        let original = read_structure(&text, "cif").unwrap();
        for format in ["cif", "poscar"] {
            let written = write_structure(&original, format).unwrap();
            let read_back = read_structure(&written, format).unwrap();
            let result =
                compare_structures(&periodic(&original), &periodic(&read_back), &tolerance);
            let measured = match &result {
                Ok(comparison) => comparison.max_displacement,
                Err(_) => 1.0,
            };
            let _ = record(Measurement::new(
                "write",
                format!("{name}/{format}"),
                "L0",
                "xtalforge round trip",
                "max_position_A",
                measured,
                tolerance.position,
            ));
            if let Err(message) = result {
                failures.push(format!("{name}/{format}: {message}"));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} round trips differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn xyz_round_trip_keeps_the_cartesian_positions() {
    let repository = root();
    let text = std::fs::read_to_string(repository.join("tests/corpus/simple/Si.cif")).unwrap();
    let original = read_structure(&text, "cif").unwrap();
    let written = write_structure(&original, "xyz").unwrap();
    let read_back = read_structure(&written, "xyz").unwrap();
    let p1 = original.p1().unwrap();
    let back = read_back.p1().unwrap();
    assert_eq!(p1.n_atoms(), back.n_atoms());
    let mut worst = 0.0_f64;
    for (left, right) in p1.atoms.iter().zip(&back.atoms) {
        let a = p1.lattice.to_cart(left.frac);
        let b = read_back.lattice().to_cart(right.frac);
        worst = worst
            .max(((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt());
    }
    let _ = record(Measurement::new(
        "write",
        "Si/xyz",
        "L0",
        "xtalforge round trip",
        "max_cartesian_A",
        worst,
        1e-5,
    ));
    assert!(worst <= 1e-5);
}
