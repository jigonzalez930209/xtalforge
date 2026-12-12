//! Integration tests for hydrogen placement (Task 4.6.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;

use xtalforge_build::{HydrogenOptions, add_hydrogens};
use xtalforge_core::{ExplicitBond, Lattice, Site, Structure, StructureBuilder, SymOp};

fn single(element: &str) -> Structure {
    let points = [(element.to_owned(), [0.0, 0.0, 0.0])];
    Structure::molecule("molecule", &points, 6.0).unwrap()
}

fn hydrogens(structure: &Structure) -> Vec<&Site> {
    structure
        .sites()
        .iter()
        .filter(|site| site.element() == "H")
        .collect()
}

fn nearest_heavy(structure: &Structure, frac: [f64; 3]) -> f64 {
    structure
        .sites()
        .iter()
        .filter(|site| site.element() != "H")
        .map(|site| structure.lattice().distance(site.frac(), frac))
        .fold(f64::INFINITY, f64::min)
}

#[test]
fn methane_gets_four_hydrogens_and_four_bonds() {
    let structure = single("C");
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    let added = hydrogens(&filled);
    assert_eq!(added.len(), 4);
    assert_eq!(filled.sites().len(), 5);
    assert_eq!(filled.bond_graph().unwrap().bonds.len(), 4);
    for hydrogen in added {
        let distance = nearest_heavy(&filled, hydrogen.frac());
        assert!((distance - 1.09).abs() < 1e-6, "distance {distance}");
    }
}

#[test]
fn water_gets_two_hydrogens() {
    let structure = single("O");
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    let added = hydrogens(&filled);
    assert_eq!(added.len(), 2);
    assert_eq!(filled.bond_graph().unwrap().bonds.len(), 2);
    for hydrogen in added {
        let distance = nearest_heavy(&filled, hydrogen.frac());
        assert!((distance - 0.96).abs() < 1e-6, "distance {distance}");
    }
}

#[test]
fn ammonia_gets_three_hydrogens() {
    let structure = single("N");
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    let added = hydrogens(&filled);
    assert_eq!(added.len(), 3);
    assert_eq!(filled.bond_graph().unwrap().bonds.len(), 3);
    for hydrogen in added {
        let distance = nearest_heavy(&filled, hydrogen.frac());
        assert!((distance - 1.01).abs() < 1e-6, "distance {distance}");
    }
}

#[test]
fn ethene_fragment_gets_four_hydrogens() {
    let structure = StructureBuilder::new("ethene", Lattice::cubic(20.0).unwrap())
        .site(Site::new("C1", "C", [0.1, 0.1, 0.1]).unwrap())
        .site(Site::new("C2", "C", [0.167, 0.1, 0.1]).unwrap())
        .explicit_bond(ExplicitBond {
            i: 0,
            j: 1,
            image: [0, 0, 0],
            order: 2.0,
            remove: false,
        })
        .build()
        .unwrap();
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    assert_eq!(hydrogens(&filled).len(), 4);
    let graph = filled.bond_graph().unwrap();
    assert_eq!(graph.bonds.len(), 5);
    assert_eq!(graph.degree(0), 3);
    assert_eq!(graph.degree(1), 3);
}

#[test]
fn custom_distance_is_used_for_every_hydrogen() {
    let options = HydrogenOptions {
        distance: 1.2,
        ..HydrogenOptions::default()
    };
    let structure = single("C");
    let filled = add_hydrogens(&structure, &options).unwrap();
    for hydrogen in hydrogens(&filled) {
        let distance = nearest_heavy(&filled, hydrogen.frac());
        assert!((distance - 1.2).abs() < 1e-6, "distance {distance}");
    }
}

#[test]
fn existing_hydrogens_are_not_duplicated() {
    let points = [
        ("O".to_owned(), [0.0, 0.0, 0.0]),
        ("H".to_owned(), [0.96, 0.0, 0.0]),
        ("H".to_owned(), [0.0, 0.96, 0.0]),
    ];
    let structure = Structure::molecule("water", &points, 6.0).unwrap();
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    assert_eq!(filled.sites().len(), 3);
    assert_eq!(hydrogens(&filled).len(), 2);
}

#[test]
fn new_labels_do_not_collide_with_existing_ones() {
    let points = [
        ("O".to_owned(), [0.0, 0.0, 0.0]),
        ("H".to_owned(), [0.96, 0.0, 0.0]),
    ];
    let structure = Structure::molecule("water", &points, 6.0).unwrap();
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    assert_eq!(filled.sites().len(), 3);
    let labels: BTreeSet<_> = filled
        .sites()
        .iter()
        .map(|site| site.label().to_owned())
        .collect();
    assert_eq!(labels.len(), 3);
}

#[test]
fn invalid_options_are_rejected() {
    let structure = single("C");
    let options = HydrogenOptions {
        distance: f64::NAN,
        ..HydrogenOptions::default()
    };
    assert!(add_hydrogens(&structure, &options).is_err());
    let options = HydrogenOptions {
        distance: -1.0,
        ..HydrogenOptions::default()
    };
    assert!(add_hydrogens(&structure, &options).is_err());

    let mut options = HydrogenOptions::default();
    options.angles.insert("C".to_owned(), 200.0);
    assert!(add_hydrogens(&structure, &options).is_err());

    let mut options = HydrogenOptions::default();
    options.angles.insert("Fe".to_owned(), 120.0);
    assert!(add_hydrogens(&structure, &options).is_err());

    let mut options = HydrogenOptions::default();
    options.angles.insert("Xx".to_owned(), 120.0);
    assert!(add_hydrogens(&structure, &options).is_err());
}

#[test]
fn crystal_fields_are_preserved() {
    let lattice = Lattice::cubic(20.0).unwrap();
    let operation = SymOp::identity();
    let structure = StructureBuilder::new("kept", lattice)
        .hall("P 1")
        .operation(operation)
        .metadata("source", serde_json::json!("test"))
        .site(Site::new("C1", "C", [0.5, 0.5, 0.5]).unwrap())
        .build()
        .unwrap();
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    assert_eq!(filled.name(), "kept");
    assert_eq!(filled.lattice(), &lattice);
    assert_eq!(filled.hall(), "P 1");
    assert_eq!(filled.operations(), &[operation]);
    assert_eq!(filled.metadata(), structure.metadata());
    assert_eq!(hydrogens(&filled).len(), 4);
}

#[test]
fn directions_follow_the_periodic_minimum_image() {
    let structure = StructureBuilder::new("periodic", Lattice::cubic(4.0).unwrap())
        .site(Site::new("O1", "O", [0.90, 0.5, 0.5]).unwrap())
        .site(Site::new("H2", "H", [0.14, 0.5, 0.5]).unwrap())
        .build()
        .unwrap();
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    assert_eq!(hydrogens(&filled).len(), 2);
    let added = filled
        .sites()
        .iter()
        .find(|site| site.label() == "H1")
        .unwrap();
    let distance = filled.lattice().distance([0.90, 0.5, 0.5], added.frac());
    assert!((distance - 0.96).abs() < 1e-6, "distance {distance}");
}

#[test]
fn coincident_bonds_have_no_direction_basis() {
    let structure = StructureBuilder::new("coincident", Lattice::cubic(20.0).unwrap())
        .site(Site::new("C1", "C", [0.1, 0.1, 0.1]).unwrap())
        .site(Site::new("N1", "N", [0.1, 0.1, 0.1]).unwrap())
        .explicit_bond(ExplicitBond {
            i: 0,
            j: 1,
            image: [0, 0, 0],
            order: 1.0,
            remove: false,
        })
        .build()
        .unwrap();
    assert!(add_hydrogens(&structure, &HydrogenOptions::default()).is_err());
}

fn distance(first: [f64; 3], second: [f64; 3]) -> f64 {
    let delta = [
        first[0] - second[0],
        first[1] - second[1],
        first[2] - second[2],
    ];
    (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt()
}

fn angle_degrees(center: [f64; 3], first: [f64; 3], second: [f64; 3]) -> f64 {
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

#[test]
fn ethene_hydrogens_use_the_trigonal_angle() {
    let structure = StructureBuilder::new("ethene", Lattice::cubic(20.0).unwrap())
        .site(Site::new("C1", "C", [0.1, 0.1, 0.1]).unwrap())
        .site(Site::new("C2", "C", [0.167, 0.1, 0.1]).unwrap())
        .explicit_bond(ExplicitBond {
            i: 0,
            j: 1,
            image: [0, 0, 0],
            order: 2.0,
            remove: false,
        })
        .build()
        .unwrap();
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    let cart = filled.cart_sites();
    for (index, point) in cart.iter().enumerate().skip(2) {
        let first = distance(cart[0], *point);
        let second = distance(cart[1], *point);
        let (anchor, other) = if first < second {
            (cart[0], cart[1])
        } else {
            (cart[1], cart[0])
        };
        let angle = angle_degrees(anchor, other, *point);
        assert!((angle - 120.0).abs() < 1.0, "H{index} C-C-H angle {angle}");
    }
}

#[test]
fn acetylene_hydrogens_are_linear() {
    let structure = StructureBuilder::new("acetylene", Lattice::cubic(20.0).unwrap())
        .site(Site::new("C1", "C", [0.1, 0.1, 0.1]).unwrap())
        .site(Site::new("C2", "C", [0.16, 0.1, 0.1]).unwrap())
        .explicit_bond(ExplicitBond {
            i: 0,
            j: 1,
            image: [0, 0, 0],
            order: 3.0,
            remove: false,
        })
        .build()
        .unwrap();
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    let cart = filled.cart_sites();
    for (index, point) in cart.iter().enumerate().skip(2) {
        let first = distance(cart[0], *point);
        let second = distance(cart[1], *point);
        let (anchor, other) = if first < second {
            (cart[0], cart[1])
        } else {
            (cart[1], cart[0])
        };
        let angle = angle_degrees(anchor, other, *point);
        assert!((angle - 180.0).abs() < 1.0, "H{index} C-C-H angle {angle}");
    }
}

#[test]
fn charged_oxygen_does_not_receive_a_hydrogen() {
    let structure = StructureBuilder::new("carboxylate", Lattice::cubic(20.0).unwrap())
        .site(Site::new("C1", "C", [0.1, 0.1, 0.1]).unwrap())
        .site(
            Site::new("O1", "O", [0.165, 0.1, 0.1])
                .unwrap()
                .with_charge(-1.0)
                .unwrap(),
        )
        .explicit_bond(ExplicitBond {
            i: 0,
            j: 1,
            image: [0, 0, 0],
            order: 1.0,
            remove: false,
        })
        .build()
        .unwrap();
    let filled = add_hydrogens(&structure, &HydrogenOptions::default()).unwrap();
    let oxygen = filled
        .sites()
        .iter()
        .find(|site| site.element() == "O")
        .unwrap()
        .frac();
    let oxygen_cart = filled.lattice().to_cart(oxygen);
    let attached = filled
        .sites()
        .iter()
        .filter(|site| site.element() == "H")
        .filter(|site| {
            let cart = filled.lattice().to_cart(site.frac());
            let delta = [
                cart[0] - oxygen_cart[0],
                cart[1] - oxygen_cart[1],
                cart[2] - oxygen_cart[2],
            ];
            (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt() < 1.2
        })
        .count();
    assert_eq!(attached, 0);
}
