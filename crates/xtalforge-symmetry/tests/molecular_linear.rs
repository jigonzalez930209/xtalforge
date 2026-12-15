//! Linear molecules in the molecular point-group detector (Task 24.1.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_symmetry::{
    molecular_point_group, molecular_point_group_operations, molecular_point_group_with_operations,
};

fn molecule(atoms: &[(&str, [f64; 3])]) -> Vec<(String, [f64; 3])> {
    atoms
        .iter()
        .map(|(element, point)| ((*element).to_owned(), *point))
        .collect()
}

#[test]
fn centrosymmetric_linear_molecules_are_d_infinity_h() {
    let co2 = molecule(&[
        ("C", [0.0, 0.0, 0.0]),
        ("O", [0.0, 0.0, 1.1621]),
        ("O", [0.0, 0.0, -1.1621]),
    ]);
    let group = molecular_point_group(&co2, 1e-3).unwrap();
    assert_eq!(group.schoenflies, "D*h");
    assert_eq!(group.order, 0);
    assert_eq!(group.proper_rotations, 0);
    assert_eq!(group.improper_operations, 0);
    assert_eq!(group.mirrors, 0);
    assert!(group.has_inversion);

    let diatomic = molecule(&[("O", [0.0, 0.0, -0.6]), ("O", [0.0, 0.0, 0.6])]);
    assert_eq!(
        molecular_point_group(&diatomic, 1e-3).unwrap().schoenflies,
        "D*h"
    );
}

#[test]
fn polar_linear_molecules_are_c_infinity_v() {
    let hcn = molecule(&[
        ("C", [0.0, 0.0, 0.0]),
        ("H", [0.0, 0.0, 1.064]),
        ("N", [0.0, 0.0, -1.156]),
    ]);
    let group = molecular_point_group(&hcn, 1e-3).unwrap();
    assert_eq!(group.schoenflies, "C*v");
    assert_eq!(group.order, 0);
    assert!(!group.has_inversion);
    assert_eq!(group.mirrors, 0);

    let hcl = molecule(&[("H", [0.0, 1.27, 0.0]), ("Cl", [0.0, 0.0, 0.0])]);
    assert_eq!(
        molecular_point_group(&hcl, 1e-3).unwrap().schoenflies,
        "C*v"
    );
}

#[test]
fn linear_operation_lists_are_rejected_but_non_linear_groups_have_operations() {
    let co2 = molecule(&[
        ("C", [0.0, 0.0, 0.0]),
        ("O", [0.0, 0.0, 1.1621]),
        ("O", [0.0, 0.0, -1.1621]),
    ]);
    assert!(molecular_point_group_operations(&co2, 1e-3).is_err());
    assert!(molecular_point_group_with_operations(&co2, 1e-3).is_err());

    let water = molecule(&[
        ("O", [0.0, 0.0, 0.0]),
        ("H", [0.757, 0.586, 0.0]),
        ("H", [-0.757, 0.586, 0.0]),
    ]);
    let operations = molecular_point_group_operations(&water, 1e-3).unwrap();
    assert_eq!(operations.len(), 4);
    let (group, with_operations) = molecular_point_group_with_operations(&water, 1e-3).unwrap();
    assert_eq!(group.schoenflies, "C2v");
    assert_eq!(with_operations.len(), 4);
}

#[test]
fn linear_detection_respects_tolerance_and_rejects_degenerate_inputs() {
    let near_linear = molecule(&[
        ("C", [0.0, 0.0, 0.0]),
        ("H", [0.0, 0.0, 1.0]),
        ("N", [0.05, 0.0, -1.0]),
    ]);
    assert_eq!(
        molecular_point_group(&near_linear, 0.1)
            .unwrap()
            .schoenflies,
        "C*v"
    );
    assert_eq!(
        molecular_point_group(&near_linear, 1e-3)
            .unwrap()
            .schoenflies,
        "Cs"
    );

    let coincident = molecule(&[("C", [1.0, 1.0, 1.0]), ("C", [1.0, 1.0, 1.0])]);
    assert!(molecular_point_group(&coincident, 1e-3).is_err());
    assert!(molecular_point_group(&near_linear, 0.0).is_err());
}
