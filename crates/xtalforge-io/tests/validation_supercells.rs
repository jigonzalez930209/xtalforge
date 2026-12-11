//! Supercells against pymatgen (Task 24.2.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_testkit::structure::{
    PeriodicAtom, PeriodicStructure, StructureTolerance, compare_structures,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn periodic(structure: &xtalforge_core::Structure) -> PeriodicStructure {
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
fn diagonal_and_non_diagonal_supercells_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/supercells.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = StructureTolerance {
        lattice: 1e-9,
        position: 5e-4,
    };
    let mut failures = Vec::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let matrix = case["matrix"].as_array().unwrap();
        let p = [
            [
                matrix[0][0].as_f64().unwrap(),
                matrix[0][1].as_f64().unwrap(),
                matrix[0][2].as_f64().unwrap(),
            ],
            [
                matrix[1][0].as_f64().unwrap(),
                matrix[1][1].as_f64().unwrap(),
                matrix[1][2].as_f64().unwrap(),
            ],
            [
                matrix[2][0].as_f64().unwrap(),
                matrix[2][1].as_f64().unwrap(),
                matrix[2][2].as_f64().unwrap(),
            ],
        ];
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let supercell = structure.supercell_matrix(p).unwrap();
        let expected = PeriodicStructure::new(
            [
                [
                    case["cell"][0][0].as_f64().unwrap(),
                    case["cell"][0][1].as_f64().unwrap(),
                    case["cell"][0][2].as_f64().unwrap(),
                ],
                [
                    case["cell"][1][0].as_f64().unwrap(),
                    case["cell"][1][1].as_f64().unwrap(),
                    case["cell"][1][2].as_f64().unwrap(),
                ],
                [
                    case["cell"][2][0].as_f64().unwrap(),
                    case["cell"][2][1].as_f64().unwrap(),
                    case["cell"][2][2].as_f64().unwrap(),
                ],
            ],
            case["atoms"]
                .as_array()
                .unwrap()
                .iter()
                .map(|atom| {
                    PeriodicAtom::new(
                        atom["element"].as_str().unwrap(),
                        [
                            atom["frac"][0].as_f64().unwrap(),
                            atom["frac"][1].as_f64().unwrap(),
                            atom["frac"][2].as_f64().unwrap(),
                        ],
                    )
                })
                .collect(),
        )
        .unwrap();
        let result = compare_structures(&expected, &periodic(&supercell), &tolerance);
        let measured = match &result {
            Ok(comparison) => comparison.max_displacement,
            Err(_) => 1.0,
        };
        let _ = record(Measurement::new(
            "supercell",
            format!("{file}/{:?}", case["matrix"]),
            "L2",
            "pymatgen 2026.10.24",
            "structure_equality",
            measured,
            1e-9,
        ));
        if let Err(message) = result {
            failures.push(format!("{file} {:?}: {message}", case["matrix"]));
        }
    }
    assert!(
        failures.is_empty(),
        "{} supercells differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn a_singular_or_negative_determinant_is_rejected() {
    let repository = root();
    let text = std::fs::read_to_string(repository.join("tests/corpus/simple/Si.cif")).unwrap();
    let structure = read_cif(&text).unwrap();
    assert!(
        structure
            .supercell_matrix([[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 0.0]])
            .is_err()
    );
    assert!(
        structure
            .supercell_matrix([[-1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
            .is_err()
    );
}
