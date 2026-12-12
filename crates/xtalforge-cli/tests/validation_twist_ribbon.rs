//! CLI twist and ribbon builders against their analytic formulas
//! (Task 24.11.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

use xtalforge_testkit::{Measurement, record};

const A_GRAPHENE: f64 = 1.42 * 1.732_050_807_568_877_2;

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

fn moire_angle(i: u32, j: u32) -> f64 {
    let (i, j) = (f64::from(i), f64::from(j));
    let cosine = (i * i + 4.0 * i * j + j * j) / (2.0 * (i * i + i * j + j * j));
    cosine.clamp(-1.0, 1.0).acos().to_degrees()
}

#[test]
fn cli_twists_and_ribbons_match_the_formulas() {
    let mut worst_angle = 0.0_f64;
    for (i, j, repeats_a, repeats_b, layers) in [(2, 1, 1, 1, 2), (3, 2, 1, 1, 2)] {
        let theta = moire_angle(i, j).to_string();
        let repeats_a = repeats_a.to_string();
        let repeats_b = repeats_b.to_string();
        let layers = layers.to_string();
        let document = document(&run(&[
            "--json", "build", "twist", &repeats_a, &repeats_b, &theta, "--layers", &layers,
            "--out", "-",
        ]));
        let structure = &document["structure"];
        let expected = repeats_a.parse::<u32>().unwrap()
            * repeats_b.parse::<u32>().unwrap()
            * layers.parse::<u32>().unwrap()
            * 2
            * (i * i + i * j + j * j);
        assert_eq!(
            structure["sites"].as_array().unwrap().len(),
            expected as usize
        );
        let angle = structure["metadata"]["twist_angle"].as_f64().unwrap();
        worst_angle = worst_angle.max((angle - moire_angle(i, j)).abs());
        assert!((angle - moire_angle(i, j)).abs() <= 1e-9);
    }
    let mut worst_cell = 0.0_f64;
    for (width, length, vacuum) in [(2, 3, 12.0), (4, 2, 5.0)] {
        let document = document(&run(&[
            "--json",
            "build",
            "ribbon",
            &width.to_string(),
            &length.to_string(),
            "--vacuum",
            &vacuum.to_string(),
            "--out",
            "-",
        ]));
        let structure = &document["structure"];
        assert_eq!(
            structure["sites"].as_array().unwrap().len(),
            2 * width as usize * length as usize
        );
        let lattice = structure["lattice"].as_array().unwrap();
        let first = [
            lattice[0][0].as_f64().unwrap(),
            lattice[0][1].as_f64().unwrap(),
            lattice[0][2].as_f64().unwrap(),
        ];
        let second = [
            lattice[1][0].as_f64().unwrap(),
            lattice[1][1].as_f64().unwrap(),
            lattice[1][2].as_f64().unwrap(),
        ];
        let third = [
            lattice[2][0].as_f64().unwrap(),
            lattice[2][1].as_f64().unwrap(),
            lattice[2][2].as_f64().unwrap(),
        ];
        let lengths = [
            (first[0] * first[0] + first[1] * first[1] + first[2] * first[2]).sqrt(),
            (second[0] * second[0] + second[1] * second[1] + second[2] * second[2]).sqrt(),
            (third[0] * third[0] + third[1] * third[1] + third[2] * third[2]).sqrt(),
        ];
        let expected = [
            A_GRAPHENE * f64::from(length),
            A_GRAPHENE * f64::from(width) + vacuum,
            3.35,
        ];
        for (actual, wanted) in lengths.iter().zip(expected) {
            worst_cell = worst_cell.max((actual - wanted).abs());
            assert!((actual - wanted).abs() <= 1e-9);
        }
    }
    let _ = record(Measurement::new(
        "build_twist",
        "two commensurate moire cells",
        "L1",
        "cos(theta) = (i^2 + 4ij + j^2) / 2(i^2 + ij + j^2)",
        "max_angle_error_degree",
        worst_angle,
        1e-9,
    ));
    let _ = record(Measurement::new(
        "build_ribbon",
        "two width/length/vacuum cases",
        "L1",
        "2 * width * length atoms and the analytic cell",
        "max_cell_error_angstrom",
        worst_cell,
        1e-9,
    ));
}
