//! Embedded molecule geometry against RDKit (Task 24.11.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use std::process::Command;

use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/molecule_geometry.json"))
        .unwrap()
}

fn run(smiles: &str) -> Vec<[f64; 3]> {
    let output = Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(["--json", "molecule", "--smiles", smiles, "--out", "-"])
        .output()
        .expect("the CLI binary must run");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let document: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
    let structure = &document["structure"];
    let lattice = structure["lattice"].as_array().unwrap();
    let matrix = [
        [
            lattice[0][0].as_f64().unwrap(),
            lattice[0][1].as_f64().unwrap(),
            lattice[0][2].as_f64().unwrap(),
        ],
        [
            lattice[1][0].as_f64().unwrap(),
            lattice[1][1].as_f64().unwrap(),
            lattice[1][2].as_f64().unwrap(),
        ],
        [
            lattice[2][0].as_f64().unwrap(),
            lattice[2][1].as_f64().unwrap(),
            lattice[2][2].as_f64().unwrap(),
        ],
    ];
    structure["sites"]
        .as_array()
        .unwrap()
        .iter()
        .map(|site| {
            let frac = [
                site["frac"][0].as_f64().unwrap(),
                site["frac"][1].as_f64().unwrap(),
                site["frac"][2].as_f64().unwrap(),
            ];
            [
                frac[0] * matrix[0][0] + frac[1] * matrix[1][0] + frac[2] * matrix[2][0],
                frac[0] * matrix[0][1] + frac[1] * matrix[1][1] + frac[2] * matrix[2][1],
                frac[0] * matrix[0][2] + frac[1] * matrix[1][2] + frac[2] * matrix[2][2],
            ]
        })
        .collect()
}

fn distance(first: [f64; 3], second: [f64; 3]) -> f64 {
    ((first[0] - second[0]).powi(2)
        + (first[1] - second[1]).powi(2)
        + (first[2] - second[2]).powi(2))
    .sqrt()
}

fn angle(center: [f64; 3], first: [f64; 3], second: [f64; 3]) -> f64 {
    let a = [
        first[0] - center[0],
        first[1] - center[1],
        first[2] - center[2],
    ];
    let b = [
        second[0] - center[0],
        second[1] - center[1],
        second[2] - center[2],
    ];
    let dot = a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    let length = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt()
        * (b[0] * b[0] + b[1] * b[1] + b[2] * b[2]).sqrt();
    (dot / length).clamp(-1.0, 1.0).acos().to_degrees()
}

fn neighbours(bonds: &[[usize; 2]], center: usize) -> Vec<usize> {
    bonds
        .iter()
        .filter_map(|bond| {
            if bond[0] == center {
                Some(bond[1])
            } else if bond[1] == center {
                Some(bond[0])
            } else {
                None
            }
        })
        .collect()
}

#[test]
fn embedded_geometry_matches_rdkit() {
    let reference = fixture();
    let bond_tolerance = reference.tolerance("bond_angstrom").unwrap();
    let angle_tolerance = reference.tolerance("angle_degree").unwrap();
    let mut worst_bond = 0.0_f64;
    let mut worst_angle = 0.0_f64;
    for case in &reference.cases {
        let smiles = case["smiles"].as_str().unwrap();
        let positions = case["positions"]
            .as_array()
            .unwrap()
            .iter()
            .map(|point| {
                [
                    point[0].as_f64().unwrap(),
                    point[1].as_f64().unwrap(),
                    point[2].as_f64().unwrap(),
                ]
            })
            .collect::<Vec<_>>();
        let bonds = case["bonds"]
            .as_array()
            .unwrap()
            .iter()
            .map(|bond| {
                [
                    bond[0].as_u64().unwrap() as usize,
                    bond[1].as_u64().unwrap() as usize,
                ]
            })
            .collect::<Vec<_>>();
        let actual = run(smiles);
        assert_eq!(actual.len(), positions.len(), "{smiles}: atom count");
        for bond in &bonds {
            let error = (distance(actual[bond[0]], actual[bond[1]])
                - distance(positions[bond[0]], positions[bond[1]]))
            .abs();
            worst_bond = worst_bond.max(error);
            assert!(
                error <= bond_tolerance,
                "{smiles}: bond {bond:?} error {error}"
            );
        }
        for center in 0..positions.len() {
            let list = neighbours(&bonds, center);
            for first in 0..list.len() {
                for second in (first + 1)..list.len() {
                    let error = (angle(actual[center], actual[list[first]], actual[list[second]])
                        - angle(
                            positions[center],
                            positions[list[first]],
                            positions[list[second]],
                        ))
                    .abs();
                    worst_angle = worst_angle.max(error);
                    assert!(
                        error <= angle_tolerance,
                        "{smiles}: angle at {center} error {error}"
                    );
                }
            }
        }
    }
    let _ = record(Measurement::new(
        "molecule",
        "11 RDKit molecules",
        "L2",
        "RDKit 2026.9.3 ETKDG+MMFF",
        "max_bond_error_angstrom",
        worst_bond,
        bond_tolerance,
    ));
    let _ = record(Measurement::new(
        "molecule",
        "11 RDKit molecules",
        "L2",
        "RDKit 2026.9.3 ETKDG+MMFF",
        "max_angle_error_degree",
        worst_angle,
        angle_tolerance,
    ));
}
