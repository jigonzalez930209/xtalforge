//! CLI C20 and C60 bond lengths (Task 24.11.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

use xtalforge_testkit::{Measurement, record};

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

fn points(structure: &serde_json::Value) -> Vec<[f64; 3]> {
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

fn distances(points: &[[f64; 3]]) -> Vec<f64> {
    let mut values = Vec::new();
    for (index, first) in points.iter().enumerate() {
        for second in &points[index + 1..] {
            values.push(
                ((first[0] - second[0]).powi(2)
                    + (first[1] - second[1]).powi(2)
                    + (first[2] - second[2]).powi(2))
                .sqrt(),
            );
        }
    }
    values
}

fn check(distances: &[f64], target: f64, expected: usize) -> f64 {
    let mut count = 0usize;
    let mut worst = 0.0_f64;
    for distance in distances {
        let error = (distance - target).abs();
        if error <= 1e-6 {
            count += 1;
            worst = worst.max(error);
        }
    }
    assert_eq!(count, expected, "bonds at {target}");
    worst
}

#[test]
fn cli_fullerenes_have_the_experimental_bond_lengths() {
    let c20 = document(&run(&["--json", "build", "c20", "--out", "-"]));
    let c20_points = points(&c20["structure"]);
    assert_eq!(c20_points.len(), 20);
    let c20_bonds = distances(&c20_points);
    let c20_worst = check(&c20_bonds, 1.450, 30);
    let c60 = document(&run(&["--json", "build", "c60", "--out", "-"]));
    let c60_points = points(&c60["structure"]);
    assert_eq!(c60_points.len(), 60);
    let c60_bonds = distances(&c60_points);
    let six_six = check(&c60_bonds, 1.401, 30);
    let five_six = check(&c60_bonds, 1.458, 60);
    let _ = record(Measurement::new(
        "build_c20",
        "Ih dodecahedron",
        "L1",
        "experimental 1.450 A bond",
        "max_bond_error_angstrom",
        c20_worst,
        1e-6,
    ));
    let _ = record(Measurement::new(
        "build_c60",
        "Ih truncated icosahedron",
        "L1",
        "experimental 6:6 1.401 A and 5:6 1.458 A",
        "max_bond_error_angstrom",
        six_six.max(five_six),
        1e-6,
    ));
}
