//! Commensurate twists and nanoribbons against their analytic formulas
//! (Task 24.11.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_build::carbon::A_GRAPHENE;
use xtalforge_build::{commensurate_twist, nanoribbon};
use xtalforge_testkit::{Measurement, record};

fn moire_angle(i: u32, j: u32) -> f64 {
    let (i, j) = (f64::from(i), f64::from(j));
    let cosine = (i * i + 4.0 * i * j + j * j) / (2.0 * (i * i + i * j + j * j));
    cosine.clamp(-1.0, 1.0).acos().to_degrees()
}

fn atoms_per_layer(i: u32, j: u32) -> u32 {
    2 * (i * i + i * j + j * j)
}

#[test]
fn twists_follow_the_commensurate_angle_and_atom_count() {
    let cases = [
        (2, 1, 1, 1, 2),
        (3, 2, 1, 1, 2),
        (4, 1, 1, 1, 2),
        (5, 2, 1, 1, 2),
        (3, 2, 2, 3, 4),
    ];
    let mut worst = 0.0_f64;
    for (i, j, repeats_a, repeats_b, layers) in cases {
        let theta = moire_angle(i, j);
        let structure = commensurate_twist(repeats_a, repeats_b, theta, layers).unwrap();
        let expected = repeats_a * repeats_b * layers * atoms_per_layer(i, j);
        assert_eq!(structure.sites().len(), expected as usize, "({i},{j})");
        let metadata = structure.metadata();
        let angle = metadata["twist_angle"].as_f64().unwrap();
        worst = worst.max((angle - theta).abs());
        assert!((angle - theta).abs() <= 1e-9, "({i},{j}) angle {angle}");
        let requested = metadata["twist_requested"].as_f64().unwrap();
        assert!((requested - theta).abs() <= 1e-9);
        let graph = structure.bond_graph().unwrap();
        let mut degree = vec![0usize; structure.sites().len()];
        for bond in &graph.bonds {
            assert!(
                (bond.distance - 1.42).abs() <= 0.05,
                "({i},{j}) bond {}",
                bond.distance
            );
            degree[bond.i] += 1;
            degree[bond.j] += 1;
        }
        assert!(
            degree.iter().all(|value| *value == 3),
            "({i},{j}) degrees {degree:?}"
        );
    }
    let _ = record(Measurement::new(
        "twist",
        "five commensurate moire cells",
        "L1",
        "cos(theta) = (i^2 + 4ij + j^2) / 2(i^2 + ij + j^2)",
        "max_angle_error_degree",
        worst,
        1e-9,
    ));
}

#[test]
fn ribbons_follow_the_width_length_and_vacuum() {
    let cases = [(1, 1, 0.0), (2, 3, 12.0), (4, 2, 5.0)];
    let mut worst = 0.0_f64;
    for (width, length, vacuum) in cases {
        let ribbon = nanoribbon(width, length, vacuum).unwrap();
        assert_eq!(ribbon.sites().len(), 2 * width as usize * length as usize);
        let lengths = ribbon.lattice().lengths();
        let a = A_GRAPHENE * f64::from(length);
        let b = A_GRAPHENE * f64::from(width) + vacuum;
        worst = worst.max((lengths[0] - a).abs());
        worst = worst.max((lengths[1] - b).abs());
        worst = worst.max((lengths[2] - 3.35).abs());
        assert!((lengths[0] - a).abs() <= 1e-9);
        assert!((lengths[1] - b).abs() <= 1e-9);
        assert!((lengths[2] - 3.35).abs() <= 1e-9);
        let graph = ribbon.bond_graph().unwrap();
        for bond in &graph.bonds {
            assert!(
                (bond.distance - 1.42).abs() <= 1e-6,
                "ribbon bond {}",
                bond.distance
            );
        }
    }
    let flat = nanoribbon(2, 3, 0.0).unwrap();
    let padded = nanoribbon(2, 3, 10.0).unwrap();
    for (first, second) in flat.cart_sites().iter().zip(padded.cart_sites()) {
        assert!((first[0] - second[0]).abs() <= 1e-12);
        assert!((first[1] - second[1]).abs() <= 1e-12);
        assert!((first[2] - second[2]).abs() <= 1e-12);
    }
    let _ = record(Measurement::new(
        "ribbon",
        "three width/length/vacuum cases",
        "L1",
        "2 * width * length atoms and the analytic cell",
        "max_cell_error_angstrom",
        worst,
        1e-9,
    ));
}
