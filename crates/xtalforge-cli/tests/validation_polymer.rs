//! CLI polymer density, composition and chain geometry (Task 24.11.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

use xtalforge_testkit::{Measurement, record};

const CARBON_MASS: f64 = 12.011;
const AVOGADRO: f64 = 6.022_140_76e23;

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

#[test]
fn cli_polymers_reach_the_density_and_have_no_clashes() {
    let mut worst = 0.0_f64;
    for (smiles, expected) in [("CC", 20usize), ("C=C", 20usize)] {
        let document = document(&run(&[
            "--json",
            "build",
            "polymer",
            smiles,
            "10",
            "--density",
            "1.0",
        ]));
        let structure = &document["structure"];
        let sites = structure["sites"].as_array().unwrap();
        assert_eq!(sites.len(), expected, "{smiles}");
        assert!(sites.iter().all(|site| site["element"] == "C"));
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
        let volume = (matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
            - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
            + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]))
            .abs();
        let density = expected as f64 * CARBON_MASS / AVOGADRO / (volume * 1e-24);
        let error = (density - 1.0).abs();
        worst = worst.max(error);
        assert!(error <= 0.01, "{smiles} density {density}");
        let frac = sites
            .iter()
            .map(|site| {
                [
                    site["frac"][0].as_f64().unwrap(),
                    site["frac"][1].as_f64().unwrap(),
                    site["frac"][2].as_f64().unwrap(),
                ]
            })
            .collect::<Vec<_>>();
        let mut minimum = f64::INFINITY;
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
                minimum = minimum.min(distance);
            }
        }
        assert!(minimum >= 1.0, "{smiles} clash at {minimum}");
        assert!(document["steps"].as_array().unwrap().len() >= 4);
    }
    let _ = record(Measurement::new(
        "build_polymer",
        "CC and C=C through the CLI",
        "L2",
        "target density within 1 % and no clashes",
        "max_density_relative_error",
        worst,
        0.01,
    ));
}
