//! Standardized and primitive cells against spglib (Task 24.3.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::Lattice;
use xtalforge_io::read_cif;
use xtalforge_symmetry::{SymmetryOptions, primitive_cell, standardize};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn parameters(lattice: [[f64; 3]; 3]) -> ([f64; 3], [f64; 3]) {
    let parameters = Lattice::new(lattice).unwrap().parameters();
    let mut lengths = [parameters[0], parameters[1], parameters[2]];
    let mut angles = [parameters[3], parameters[4], parameters[5]];
    lengths.sort_by(f64::total_cmp);
    angles.sort_by(f64::total_cmp);
    (lengths, angles)
}

#[test]
fn conventional_and_primitive_cells_match_spglib() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/standardize.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let lattice_tolerance = reference.tolerance("lattice_relative").unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let slug = case["slug"].as_str().unwrap();
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        for (kind, expected_key, result) in [
            (
                "conventional",
                "conventional",
                standardize(
                    &structure,
                    SymmetryOptions {
                        symprec: 1e-3,
                        ..SymmetryOptions::default()
                    },
                ),
            ),
            (
                "primitive",
                "primitive",
                primitive_cell(
                    &structure,
                    SymmetryOptions {
                        symprec: 1e-3,
                        ..SymmetryOptions::default()
                    },
                ),
            ),
        ] {
            let expected = &case[expected_key];
            let result = result.unwrap_or_else(|error| panic!("{slug}/{kind}: {error}"));
            let p1 = result.structure.p1().unwrap();
            let expected_atoms = expected["types"].as_array().unwrap().len();
            let expected_volume = expected["volume"].as_f64().unwrap();
            let volume_error = (p1.lattice.volume() - expected_volume).abs() / expected_volume;
            let expected_cell = {
                let mut cell = [[0.0; 3]; 3];
                for row in 0..3 {
                    for column in 0..3 {
                        cell[row][column] = expected["lattice"][row][column].as_f64().unwrap();
                    }
                }
                cell
            };
            let (ours_lengths, ours_angles) = parameters(result.structure.lattice().matrix());
            let (expected_lengths, expected_angles) = parameters(expected_cell);
            let mut parameter_error = 0.0_f64;
            for axis in 0..3 {
                parameter_error = parameter_error.max(
                    (ours_lengths[axis] - expected_lengths[axis]).abs() / expected_lengths[axis],
                );
                parameter_error =
                    parameter_error.max((ours_angles[axis] - expected_angles[axis]).abs());
            }
            let passed = p1.n_atoms() == expected_atoms
                && volume_error <= lattice_tolerance
                && parameter_error <= lattice_tolerance
                && result.dataset.number == expected["number"].as_u64().unwrap() as u32;
            let _ = record(Measurement::new(
                "standardize",
                format!("{slug}/{kind}"),
                "L2",
                "spglib 2.8.0",
                "lattice_relative",
                parameter_error.max(volume_error),
                lattice_tolerance,
            ));
            if !passed {
                worst = 1.0;
                failures.push(format!(
                    "{slug}/{kind}: atoms {}/{} volume {volume_error:.3e} parameter {parameter_error:.3e} number {}",
                    p1.n_atoms(),
                    expected_atoms,
                    result.dataset.number
                ));
            }
        }
    }
    assert!(worst <= 0.5, "at least one standardization differs");
    assert!(
        failures.is_empty(),
        "{} standardizations differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
