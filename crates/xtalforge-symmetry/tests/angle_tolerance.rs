//! Angle-tolerance units on the Rust surface (Task 23.2.13).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::Path;

use xtalforge_io::read_cif;
use xtalforge_symmetry::{SymmetryOptions, detect_symmetry};

fn nacl() -> xtalforge_core::Structure {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/materials/nacl.cif");
    read_cif(&std::fs::read_to_string(path).expect("NaCl")).expect("CIF")
}

#[test]
fn degrees_and_radians_agree() {
    let structure = nacl();
    let degrees = detect_symmetry(
        &structure,
        SymmetryOptions {
            symprec: 1e-3,
            angle_tolerance_degrees: Some(5.0),
            ..SymmetryOptions::default()
        },
    )
    .expect("degrees");
    let radians = detect_symmetry(
        &structure,
        SymmetryOptions {
            symprec: 1e-3,
            angle_tolerance: Some(5.0_f64.to_radians()),
            ..SymmetryOptions::default()
        },
    )
    .expect("radians");
    assert_eq!(degrees.number, 225);
    assert_eq!(degrees.number, radians.number);
    assert_eq!(degrees.operations.len(), radians.operations.len());
}

#[test]
fn non_positive_degrees_are_rejected() {
    let structure = nacl();
    let error = detect_symmetry(
        &structure,
        SymmetryOptions {
            angle_tolerance_degrees: Some(0.0),
            ..SymmetryOptions::default()
        },
    )
    .expect_err("zero tolerance");
    assert!(error.message().contains("angle tolerance"));
}
