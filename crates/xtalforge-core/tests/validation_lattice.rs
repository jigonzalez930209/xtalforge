//! Lattice volumes and minimum images against gemmi, ASE and brute force
//! (Task 24.2.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use std::path::{Path, PathBuf};
use xtalforge_core::{Lattice, cell_volume, lattice_info, lattice_minimum_image};
use xtalforge_testkit::strategies::arb_lattice;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn relative(actual: f64, expected: f64) -> f64 {
    (actual - expected).abs() / expected.abs().max(1e-12)
}

fn determinant(matrix: [[f64; 3]; 3]) -> f64 {
    matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
}

#[test]
fn ten_thousand_generated_cells_match_gemmi_and_ase() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/cell_geometry_proptest.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("volume_relative").unwrap();
    assert_eq!(reference.cases.len(), 10_000);
    let mut worst_gemmi = 0.0_f64;
    let mut worst_ase = 0.0_f64;
    for (index, case) in reference.cases.iter().enumerate() {
        let a = case["a"].as_f64().unwrap();
        let b = case["b"].as_f64().unwrap();
        let c = case["c"].as_f64().unwrap();
        let alpha = case["alpha"].as_f64().unwrap();
        let beta = case["beta"].as_f64().unwrap();
        let gamma = case["gamma"].as_f64().unwrap();
        let volume = cell_volume(a, b, c, alpha, beta, gamma).unwrap();
        let lattice = lattice_info(a, b, c, alpha, beta, gamma).unwrap();
        let lattice_volume = lattice.volume();
        let internal = relative(volume, lattice_volume);
        assert!(
            internal <= tolerance,
            "cell {index}: cell_volume {volume} vs lattice_info {lattice_volume}"
        );
        for (tool, key) in [("gemmi", "gemmi_volume"), ("ase", "ase_volume")] {
            let expected = case[key].as_f64().unwrap();
            let difference = relative(volume, expected);
            if tool == "gemmi" {
                worst_gemmi = worst_gemmi.max(difference);
            } else {
                worst_ase = worst_ase.max(difference);
            }
            let _ = record(Measurement::new(
                "lattice_cell_volume",
                format!("generated {index}"),
                "L2",
                tool,
                "volume relative error",
                difference,
                tolerance,
            ));
            assert!(
                difference <= tolerance,
                "cell {index} {tool}: {volume} vs {expected} (error {difference:.3e})"
            );
        }
        let reciprocal = lattice.reciprocal(false).unwrap();
        let product = reciprocal.volume() * lattice_volume;
        assert!(
            (product - 1.0).abs() <= tolerance,
            "cell {index}: reciprocal volume product {product}"
        );
    }
    assert!(worst_gemmi <= tolerance);
    assert!(worst_ase <= tolerance);
}

fn brute_force_with_range(
    lattice: &Lattice,
    delta: [f64; 3],
    range: i32,
) -> ([f64; 3], f64, usize) {
    let mut best = [f64::INFINITY; 3];
    let mut best_squared = f64::INFINITY;
    let mut minimizers = Vec::new();
    for i in -range..=range {
        for j in -range..=range {
            for k in -range..=range {
                let shifted = [
                    delta[0] + f64::from(i),
                    delta[1] + f64::from(j),
                    delta[2] + f64::from(k),
                ];
                let cart = lattice.to_cart(shifted);
                let squared = cart[0] * cart[0] + cart[1] * cart[1] + cart[2] * cart[2];
                let scale = 1.0 + best_squared.max(0.0);
                if !best_squared.is_finite() || squared < best_squared - 1e-12 * scale {
                    best_squared = squared;
                    best = cart;
                    minimizers.clear();
                    minimizers.push(cart);
                } else if (squared - best_squared).abs() <= 1e-12 * scale {
                    minimizers.push(cart);
                }
            }
        }
    }
    (best, best_squared.sqrt(), minimizers.len())
}

fn brute_force(lattice: &Lattice, delta: [f64; 3]) -> ([f64; 3], f64, usize) {
    brute_force_with_range(lattice, delta, 3)
}

fn check_minimum_image(lattice: &Lattice, delta: [f64; 3]) {
    let (fractional, reported) = lattice.minimum_image(delta);
    let distance = lattice.to_cart(fractional);
    let (brute_vector, brute_distance, minimizers) = brute_force(lattice, delta);
    assert!(
        (reported - brute_distance).abs() <= 1e-12,
        "delta {delta:?}: reported {reported} vs brute force {brute_distance}"
    );
    let norm =
        (distance[0] * distance[0] + distance[1] * distance[1] + distance[2] * distance[2]).sqrt();
    assert!(
        (norm - reported).abs() <= 1e-12,
        "delta {delta:?}: vector {distance:?} norm {norm} vs reported {reported}"
    );
    if minimizers == 1 {
        for axis in 0..3 {
            assert!(
                (distance[axis] - brute_vector[axis]).abs() <= 1e-12,
                "delta {delta:?}: {distance:?} vs {brute_vector:?}"
            );
        }
    }
    let free = lattice_minimum_image(
        lattice.parameters()[0],
        lattice.parameters()[1],
        lattice.parameters()[2],
        lattice.parameters()[3],
        lattice.parameters()[4],
        lattice.parameters()[5],
        delta,
    )
    .unwrap();
    assert!((free.1 - reported).abs() <= 1e-12);
}

#[test]
fn minimum_image_matches_brute_force_on_skewed_cells() {
    let cells = [
        [[3.0, 0.0, 0.0], [2.8, 1.0, 0.0], [2.8, 0.0, 1.0]],
        [[2.0, 0.0, 0.0], [1.9, 0.5, 0.0], [1.8, 0.2, 0.6]],
        [[5.0, 0.0, 0.0], [-2.0, 4.0, 0.0], [1.5, -1.2, 4.5]],
        [[3.1, 0.0, 0.0], [0.2, 2.9, 0.0], [1.4, 0.9, 3.3]],
    ];
    let values = [-0.9, -0.5, -0.1, 0.0, 0.13, 0.37, 0.61, 0.9];
    for matrix in cells {
        let lattice = Lattice::new(matrix).unwrap();
        for x in values {
            for y in values {
                for z in values {
                    check_minimum_image(&lattice, [x, y, z]);
                }
            }
        }
    }
}

fn moderate_cell() -> impl Strategy<Value = [f64; 6]> {
    (
        2.0_f64..10.0,
        2.0_f64..10.0,
        2.0_f64..10.0,
        60.0_f64..120.0,
        60.0_f64..120.0,
        60.0_f64..120.0,
    )
        .prop_map(|(a, b, c, alpha, beta, gamma)| [a, b, c, alpha, beta, gamma])
        .prop_filter("non-degenerate cell", |values| {
            let [_, _, _, alpha, beta, gamma] = *values;
            let (ca, cb, cg) = (
                alpha.to_radians().cos(),
                beta.to_radians().cos(),
                gamma.to_radians().cos(),
            );
            1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg > 0.1
        })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(10_000))]

    #[test]
    fn generated_cells_keep_the_volume_and_reciprocal_identities(spec in arb_lattice()) {
        let [a, b, c, alpha, beta, gamma] = spec.parameters;
        let Ok(lattice) = lattice_info(a, b, c, alpha, beta, gamma) else {
            return Ok(());
        };
        // Near-flat cells lose the volume to cancellation; no f64 formula
        // holds 1e-12 relative there.
        let [ca, cb, cg] = [alpha, beta, gamma].map(|angle| angle.to_radians().cos());
        if 1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg < 1e-2 {
            return Ok(());
        }
        let volume = cell_volume(a, b, c, alpha, beta, gamma).unwrap();
        prop_assert!(relative(volume, lattice.volume()) <= 1e-12);
        let matrix = lattice.matrix();
        prop_assert!(relative(volume, determinant(matrix).abs()) <= 1e-12);
        let parameters = lattice.parameters();
        for (actual, expected) in parameters.iter().zip([a, b, c, alpha, beta, gamma]) {
            prop_assert!((actual - expected).abs() <= 1e-9);
        }
        let reciprocal = lattice.reciprocal(false).unwrap();
        prop_assert!((reciprocal.volume() * volume - 1.0).abs() <= 1e-9);
        let two_pi = lattice.reciprocal(true).unwrap();
        let expected = (2.0 * std::f64::consts::PI).powi(3) / volume;
        prop_assert!(relative(two_pi.volume(), expected) <= 1e-9);
    }

    #[test]
    fn generated_minimum_images_match_brute_force(parameters in moderate_cell()) {
        let [a, b, c, alpha, beta, gamma] = parameters;
        let Ok(lattice) = lattice_info(a, b, c, alpha, beta, gamma) else {
            return Ok(());
        };
        let delta = [0.73, -0.41, 0.19];
        // The moderate range keeps the true minimum inside the 7^3 window
        // that Task 24.2.2 requires; the fixed cells above cover stronger skew.
        let (_, brute_distance, _) = brute_force(&lattice, delta);
        let (_, reported) = lattice.minimum_image(delta);
        prop_assert!((reported - brute_distance).abs() <= 1e-12);
    }
}
