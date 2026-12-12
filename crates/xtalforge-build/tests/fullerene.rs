//! Integration tests for the fullerene builders (Task 6.7 / 24.11.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_build::fullerene;
use xtalforge_core::rings;
use xtalforge_symmetry::molecular_point_group;
use xtalforge_testkit::{Measurement, record};

const C60_66: f64 = 1.401;
const C60_56: f64 = 1.458;
const C20_BOND: f64 = 1.450;

fn point_group(ball: &xtalforge_core::Structure) -> String {
    let points = ball
        .cart_sites()
        .into_iter()
        .map(|point| ("C".to_owned(), point))
        .collect::<Vec<_>>();
    molecular_point_group(&points, 0.1).unwrap().schoenflies
}

#[test]
fn c60_has_ih_symmetry_and_the_experimental_bond_lengths() {
    let ball = fullerene(60).unwrap();
    assert_eq!(ball.sites().len(), 60);
    assert_eq!(ball.formula(), "C60");
    assert!(ball.is_p1());
    let graph = ball.bond_graph().unwrap();
    assert_eq!(graph.bonds.len(), 90);
    let mut six_six = 0usize;
    let mut five_six = 0usize;
    let mut worst = 0.0_f64;
    for bond in &graph.bonds {
        if (bond.distance - C60_66).abs() <= 1e-6 {
            six_six += 1;
            worst = worst.max((bond.distance - C60_66).abs());
        } else if (bond.distance - C60_56).abs() <= 1e-6 {
            five_six += 1;
            worst = worst.max((bond.distance - C60_56).abs());
        } else {
            panic!("unexpected C60 bond {}", bond.distance);
        }
    }
    assert_eq!(six_six, 30);
    assert_eq!(five_six, 60);
    assert_eq!(point_group(&ball), "Ih");
    let cycles = rings(&ball, 8).unwrap();
    assert_eq!(cycles.iter().filter(|ring| ring.size() == 5).count(), 12);
    assert_eq!(cycles.iter().filter(|ring| ring.size() == 6).count(), 20);
    let _ = record(Measurement::new(
        "build_c60",
        "Ih truncated icosahedron",
        "L1",
        "experimental 6:6 1.401 A and 5:6 1.458 A",
        "max_bond_error_angstrom",
        worst,
        1e-6,
    ));
}

#[test]
fn c20_has_ih_symmetry_and_equal_bonds() {
    let ball = fullerene(20).unwrap();
    assert_eq!(ball.sites().len(), 20);
    assert_eq!(ball.formula(), "C20");
    let graph = ball.bond_graph().unwrap();
    assert_eq!(graph.bonds.len(), 30);
    let mut worst = 0.0_f64;
    for bond in &graph.bonds {
        worst = worst.max((bond.distance - C20_BOND).abs());
        assert!(
            (bond.distance - C20_BOND).abs() <= 1e-6,
            "C20 bond {}",
            bond.distance
        );
    }
    assert_eq!(point_group(&ball), "Ih");
    let cycles = rings(&ball, 8).unwrap();
    assert_eq!(cycles.len(), 12);
    assert!(cycles.iter().all(|ring| ring.size() == 5));
    let _ = record(Measurement::new(
        "build_c20",
        "Ih dodecahedron",
        "L1",
        "experimental 1.450 A bond",
        "max_bond_error_angstrom",
        worst,
        1e-6,
    ));
}

#[test]
fn unsupported_fullerenes_are_rejected() {
    assert!(fullerene(70).is_err());
    assert!(fullerene(0).is_err());
}
