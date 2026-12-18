//! CLI carbon builders against ASE (Task 24.11.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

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
    ReferenceFile::load(repository.join("tests/reference/materials/carbon_ase.json")).unwrap()
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn document(output: &Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).unwrap()
}

fn cart(structure: &serde_json::Value) -> Vec<[f64; 3]> {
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

#[test]
fn cli_nanotubes_and_graphene_match_the_ase_fixture() {
    let reference = fixture();
    let mut worst_nanotube = 0.0_f64;
    let mut worst_graphene = 0.0_f64;
    let mut nanotubes = 0_usize;
    let mut sheets = 0_usize;
    for case in &reference.cases {
        match case["kind"].as_str().unwrap() {
            "nanotube" => {
                let n = case["n"].as_i64().unwrap().to_string();
                let m = case["m"].as_i64().unwrap().to_string();
                if !matches!(
                    (n.as_str(), m.as_str()),
                    ("5", "5") | ("9", "0") | ("6", "4") | ("20", "19")
                ) {
                    continue;
                }
                let output = document(&run(&[
                    "--json", "build", "nanotube", "--length", "1", &n, &m, "--vacuum", "0",
                    "--out", "-",
                ]));
                let structure = &output["structure"];
                assert_eq!(
                    structure["sites"].as_array().unwrap().len(),
                    case["count"].as_u64().unwrap() as usize
                );
                let translation = case["translation"].as_f64().unwrap();
                let matrix = structure["lattice"].as_array().unwrap();
                let measured = matrix[1][1].as_f64().unwrap();
                assert!((measured - translation).abs() <= 1e-6);
                let points = cart(structure);
                let width = matrix[0][0].as_f64().unwrap();
                let radius = points
                    .iter()
                    .map(|point| {
                        let x = point[0] - width / 2.0;
                        let z = point[2] - width / 2.0;
                        (x * x + z * z).sqrt()
                    })
                    .sum::<f64>()
                    / points.len() as f64;
                let diameter = case["diameter"].as_f64().unwrap();
                worst_nanotube = worst_nanotube.max((2.0 * radius - diameter).abs());
                assert!((2.0 * radius - diameter).abs() <= 1e-6);
                nanotubes += 1;
            }
            "graphene" => {
                let nx = case["nx"].as_u64().unwrap().to_string();
                let ny = case["ny"].as_u64().unwrap().to_string();
                let output = document(&run(&[
                    "--json", "build", "graphene", &nx, &ny, "--vacuum", "0", "--out", "-",
                ]));
                let structure = &output["structure"];
                assert_eq!(
                    structure["sites"].as_array().unwrap().len(),
                    case["count"].as_u64().unwrap() as usize
                );
                let matrix = structure["lattice"].as_array().unwrap();
                let lattice = matrix[0][0].as_f64().unwrap() / case["nx"].as_f64().unwrap();
                worst_graphene =
                    worst_graphene.max((lattice - case["lattice"].as_f64().unwrap()).abs());
                assert!((lattice - case["lattice"].as_f64().unwrap()).abs() <= 1e-9);
                sheets += 1;
            }
            other => panic!("unknown case kind {other}"),
        }
    }
    assert_eq!(nanotubes, 4);
    assert_eq!(sheets, 4);
    let _ = record(Measurement::new(
        "build_nanotube",
        "4 (n,m) pairs up to (20,19)",
        "L2",
        "ASE 3.29.0 nanotube",
        "max_diameter_error_angstrom",
        worst_nanotube,
        1e-6,
    ));
    let _ = record(Measurement::new(
        "build_graphene",
        "4 graphene supercells",
        "L2",
        "ASE 3.29.0 graphene",
        "max_lattice_error_angstrom",
        worst_graphene,
        1e-9,
    ));
}
