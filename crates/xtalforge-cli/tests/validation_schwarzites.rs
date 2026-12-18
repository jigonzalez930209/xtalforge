//! CLI schwarzite coordination against the recorded goldens (Task 24.11.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

use xtalforge_testkit::{Measurement, record};

const CUTOFF: f64 = 1.82;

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

fn coordination(structure: &serde_json::Value) -> Vec<usize> {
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
    let frac = structure["sites"]
        .as_array()
        .unwrap()
        .iter()
        .map(|site| {
            [
                site["frac"][0].as_f64().unwrap(),
                site["frac"][1].as_f64().unwrap(),
                site["frac"][2].as_f64().unwrap(),
            ]
        })
        .collect::<Vec<_>>();
    let mut degree = vec![0usize; frac.len()];
    for first in 0..frac.len() {
        for second in (first + 1)..frac.len() {
            let mut delta = [0.0; 3];
            for axis in 0..3 {
                delta[axis] = frac[second][axis] - frac[first][axis];
                delta[axis] -= delta[axis].round();
            }
            let cart = [
                delta[0] * matrix[0][0] + delta[1] * matrix[1][0] + delta[2] * matrix[2][0],
                delta[0] * matrix[0][1] + delta[1] * matrix[1][1] + delta[2] * matrix[2][1],
                delta[0] * matrix[0][2] + delta[1] * matrix[1][2] + delta[2] * matrix[2][2],
            ];
            let distance = (cart[0] * cart[0] + cart[1] * cart[1] + cart[2] * cart[2]).sqrt();
            if distance < CUTOFF {
                degree[first] += 1;
                degree[second] += 1;
            }
        }
    }
    let mut histogram = vec![0usize; 5];
    for value in &degree {
        histogram[*value.min(&4)] += 1;
    }
    histogram
}

#[test]
fn cli_schwarzites_match_the_recorded_coordination() {
    for (name, expected_atoms, expected) in [
        ("ztc", 230usize, vec![0usize, 0, 0, 230, 0]),
        ("schwarzite", 180usize, vec![0usize, 0, 0, 180, 0]),
    ] {
        let output = document(&run(&["--json", "build", name, "--out", "-"]));
        let structure = &output["structure"];
        assert_eq!(
            structure["sites"].as_array().unwrap().len(),
            expected_atoms,
            "{name}"
        );
        assert_eq!(coordination(structure), expected, "{name}");
        let capability = format!("build_{name}");
        let _ = record(Measurement::new(
            capability,
            format!("{name} 16 samples, 12 A cell"),
            "L3",
            format!("recorded {name} golden"),
            "coordination_mismatches",
            0.0,
            1e-6,
        ));
    }
}
