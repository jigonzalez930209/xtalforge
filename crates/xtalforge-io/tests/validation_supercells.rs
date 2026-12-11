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

fn periodic_from_json(expected: &serde_json::Value) -> PeriodicStructure {
    PeriodicStructure::new(
        [
            [
                expected["cell"][0][0].as_f64().unwrap(),
                expected["cell"][0][1].as_f64().unwrap(),
                expected["cell"][0][2].as_f64().unwrap(),
            ],
            [
                expected["cell"][1][0].as_f64().unwrap(),
                expected["cell"][1][1].as_f64().unwrap(),
                expected["cell"][1][2].as_f64().unwrap(),
            ],
            [
                expected["cell"][2][0].as_f64().unwrap(),
                expected["cell"][2][1].as_f64().unwrap(),
                expected["cell"][2][2].as_f64().unwrap(),
            ],
        ],
        expected["atoms"]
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
    .unwrap()
}

#[test]
fn diagonal_and_non_diagonal_supercells_match_pymatgen_and_ase() {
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
        for (tool, expected) in [("pymatgen", case), ("ase", &case["ase"])] {
            let expected_structure = periodic_from_json(expected);
            let result = compare_structures(&expected_structure, &periodic(&supercell), &tolerance);
            let measured = match &result {
                Ok(comparison) => comparison.max_displacement,
                Err(_) => 1.0,
            };
            let _ = record(Measurement::new(
                "supercell",
                format!("{file}/{:?}", case["matrix"]),
                "L2",
                tool,
                "structure_equality",
                measured,
                1e-9,
            ));
            if let Err(message) = result {
                failures.push(format!("{file} {:?} {tool}: {message}", case["matrix"]));
            }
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
fn optimal_supercells_match_the_ase_length_score() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/optimal_supercells.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("score_absolute").unwrap();
    let mut worst = 0.0_f64;
    let mut failures = Vec::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let cells = case["cells"].as_u64().unwrap() as u32;
        let expected = case["score"].as_f64().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let choice = xtalforge_core::optimal_supercell(&structure, cells).unwrap();
        let actual = ase_length_score(choice.structure.lattice());
        let declared = (choice.score - expected).abs();
        let difference = (actual - expected).abs().max(declared);
        worst = worst.max(difference);
        let _ = record(Measurement::new(
            "optimal_supercell",
            format!("{file}/{cells}"),
            "L2",
            "ASE 3.29.0 find_optimal_cell_shape",
            "length score",
            difference,
            tolerance,
        ));
        let determinant = determinant(choice.matrix);
        if difference > tolerance {
            failures.push(format!("{file}/{cells}: {actual} vs {expected}"));
        }
        assert_eq!(choice.cells, cells);
        assert!(
            (determinant - f64::from(cells)).abs() <= 1e-9,
            "{file}/{cells}: determinant {determinant}"
        );
        assert_eq!(
            choice.structure.sites().len(),
            structure.p1().unwrap().atoms.len() * cells as usize
        );
    }
    assert!(
        failures.is_empty(),
        "{} optimal supercells differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(worst <= tolerance);
    let text = std::fs::read_to_string(repository.join("tests/corpus/simple/Si.cif")).unwrap();
    let structure = read_cif(&text).unwrap();
    assert!(xtalforge_core::optimal_supercell(&structure, 0).is_err());
}

fn ase_length_score(lattice: &xtalforge_core::Lattice) -> f64 {
    let target = lattice.volume().cbrt();
    lattice
        .matrix()
        .iter()
        .map(|row| {
            let length = (row[0] * row[0] + row[1] * row[1] + row[2] * row[2]).sqrt();
            let difference = length / target - 1.0;
            difference * difference
        })
        .sum::<f64>()
        .sqrt()
}

fn determinant(matrix: [[f64; 3]; 3]) -> f64 {
    matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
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
