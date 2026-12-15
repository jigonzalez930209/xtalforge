//! Integration tests for multicomponent SQS and the binary backward
//! compatibility of the original entry point.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_analysis::{
    MulticomponentSqsOptions, SqsOptions, multicomponent_sqs, special_quasirandom,
};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};

fn binary_alloy() -> Structure {
    StructureBuilder::new("binary", Lattice::cubic(3.0).unwrap())
        .site(
            Site::new("Na1", "Na", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap(),
        )
        .site(
            Site::new("K1", "K", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap(),
        )
        .build()
        .unwrap()
}

fn ternary_alloy() -> Structure {
    StructureBuilder::new("ternary", Lattice::cubic(3.0).unwrap())
        .site(
            Site::new("Na1", "Na", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(1.0 / 3.0)
                .unwrap(),
        )
        .site(
            Site::new("K1", "K", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(1.0 / 3.0)
                .unwrap(),
        )
        .site(
            Site::new("Li1", "Li", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(1.0 / 3.0)
                .unwrap(),
        )
        .build()
        .unwrap()
}

fn ternary_options() -> MulticomponentSqsOptions {
    MulticomponentSqsOptions {
        supercell: [3, 1, 1],
        seed: 42,
        cutoff: 3.1,
        iterations: 500,
        max_order: 4,
        distance_tolerance: 0.1,
        max_clusters: 10_000,
        concentration_tolerance: 1e-6,
        pair_weight: 1.0,
        triplet_weight: 0.25,
        quadruplet_weight: 0.1,
        pair_targets: Vec::new(),
        triplet_targets: Vec::new(),
        quadruplet_targets: Vec::new(),
    }
}

#[test]
fn ternary_sqs_is_reproducible_and_preserves_counts() {
    let first = multicomponent_sqs(&ternary_alloy(), &ternary_options()).unwrap();
    let second = multicomponent_sqs(&ternary_alloy(), &ternary_options()).unwrap();
    assert_eq!(first, second);
    assert_eq!(first.assignment.len(), 3);
    assert_eq!(first.species.len(), 3);
    assert_eq!(first.fractions.len(), 3);
    assert!(!first.pair_shells.is_empty());
    assert!(!first.triplet_shells.is_empty());
    assert!(first.objective.is_finite());
    for label in ["Na", "K", "Li"] {
        assert_eq!(
            first
                .assignment
                .iter()
                .filter(|species| **species == label)
                .count(),
            1
        );
    }
}

#[test]
fn binary_entry_point_is_unchanged() {
    let options = SqsOptions {
        supercell: [2, 2, 2],
        seed: 11,
        cutoff: 5.0,
        iterations: 500,
        ..SqsOptions::default()
    };
    let binary = special_quasirandom(&binary_alloy(), &options).unwrap();
    assert_eq!(binary.assignment.len(), 8);
    assert!(!binary.shells.is_empty());
    assert!(binary.objective.is_finite());
    let multicomponent = multicomponent_sqs(
        &binary_alloy(),
        &MulticomponentSqsOptions {
            supercell: [2, 2, 2],
            seed: 11,
            cutoff: 5.0,
            iterations: 500,
            ..MulticomponentSqsOptions::default()
        },
    )
    .unwrap();
    assert_eq!(multicomponent.assignment.len(), 8);
    assert!(!multicomponent.pair_shells.is_empty());
}

#[test]
fn quadruplet_shells_are_reported() {
    let options = MulticomponentSqsOptions {
        supercell: [2, 2, 2],
        seed: 3,
        cutoff: 4.5,
        iterations: 200,
        max_order: 4,
        max_clusters: 10_000,
        ..MulticomponentSqsOptions::default()
    };
    let result = multicomponent_sqs(&binary_alloy(), &options).unwrap();
    let first = result
        .quadruplet_shells
        .first()
        .expect("a quadruplet shell");
    assert!(first.distance.abs() > 1e-6, "distance {}", first.distance);
    assert!(first.correlation.abs() <= 1.0 + 1e-12);
    for shell in &result.quadruplet_shells {
        assert!((shell.correlation - shell.target).abs() <= 1.0 + 1e-12);
        assert_ne!(shell.clusters, 0);
    }
}

#[test]
fn target_lengths_and_option_ranges_are_validated() {
    let mut options = ternary_options();
    options.pair_targets = vec![1.0, 2.0];
    assert!(multicomponent_sqs(&ternary_alloy(), &options).is_err());
    let mut options = ternary_options();
    options.iterations = 0;
    assert!(multicomponent_sqs(&ternary_alloy(), &options).is_err());
    let mut options = ternary_options();
    options.supercell = [2, 1, 1];
    assert!(multicomponent_sqs(&ternary_alloy(), &options).is_err());
}

#[test]
fn an_ordered_structure_is_rejected() {
    let ordered = StructureBuilder::new("ordered", Lattice::cubic(3.0).unwrap())
        .site(Site::new("Na1", "Na", [0.0, 0.0, 0.0]).unwrap())
        .build()
        .unwrap();
    assert!(multicomponent_sqs(&ordered, &ternary_options()).is_err());
}

fn two_sublattices() -> Structure {
    StructureBuilder::new("two-sublattices", Lattice::cubic(4.0).unwrap())
        .site(
            Site::new("A1", "Na", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap(),
        )
        .site(
            Site::new("A2", "K", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap(),
        )
        .site(
            Site::new("B1", "Cl", [0.5, 0.5, 0.5])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap(),
        )
        .site(
            Site::new("B2", "Br", [0.5, 0.5, 0.5])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap(),
        )
        .build()
        .unwrap()
}

#[test]
fn multiple_sublattices_are_reproducible_and_preserve_each_group() {
    let options = MulticomponentSqsOptions {
        supercell: [2, 1, 1],
        seed: 17,
        cutoff: 4.5,
        iterations: 300,
        max_order: 3,
        ..MulticomponentSqsOptions::default()
    };
    let first = multicomponent_sqs(&two_sublattices(), &options).unwrap();
    let second = multicomponent_sqs(&two_sublattices(), &options).unwrap();
    assert_eq!(first, second);
    assert_eq!(first.assignment.len(), 4);
    assert_eq!(first.species, vec!["Br", "Cl", "K", "Na"]);
    assert_eq!(first.fractions.len(), 4);
    for fraction in &first.fractions {
        assert!((fraction - 0.25).abs() < 1e-12);
    }
    assert_eq!(
        first
            .assignment
            .iter()
            .filter(|label| *label == "Na" || *label == "K")
            .count(),
        2
    );
    assert_eq!(
        first
            .assignment
            .iter()
            .filter(|label| *label == "Cl" || *label == "Br")
            .count(),
        2
    );
    assert_eq!(
        first
            .assignment
            .iter()
            .filter(|label| *label == "Na")
            .count(),
        1
    );
    assert_eq!(
        first
            .assignment
            .iter()
            .filter(|label| *label == "K")
            .count(),
        1
    );
    assert!(!first.pair_shells.is_empty());
    assert!(!first.triplet_shells.is_empty());
    assert!(first.objective.is_finite());
    assert!(first.structure.sites().len() == 4);
}

#[test]
fn split_positions_in_one_group_are_supported() {
    let structure = StructureBuilder::new("split", Lattice::cubic(5.0).unwrap())
        .site(
            Site::new("A1", "Na", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap()
                .with_disorder_group(1),
        )
        .site(
            Site::new("A2", "K", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap()
                .with_disorder_group(1),
        )
        .site(
            Site::new("A3", "Na", [0.25, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap()
                .with_disorder_group(1),
        )
        .site(
            Site::new("A4", "K", [0.25, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap()
                .with_disorder_group(1),
        )
        .build()
        .unwrap();
    let options = MulticomponentSqsOptions {
        supercell: [2, 1, 1],
        seed: 3,
        cutoff: 4.5,
        iterations: 100,
        max_order: 2,
        ..MulticomponentSqsOptions::default()
    };
    let result = multicomponent_sqs(&structure, &options).unwrap();
    assert_eq!(result.assignment.len(), 4);
    assert_eq!(result.species, vec!["K", "Na"]);
    assert_eq!(
        result
            .assignment
            .iter()
            .filter(|label| *label == "Na")
            .count(),
        2
    );
    assert_eq!(
        result
            .assignment
            .iter()
            .filter(|label| *label == "K")
            .count(),
        2
    );
    assert_eq!(result.structure.sites().len(), 4);
}
