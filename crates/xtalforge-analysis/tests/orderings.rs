//! Integration tests for occupancy-constrained orderings and Ewald ranking.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_analysis::{OrderingOptions, orderings};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};

fn zno_disordered() -> Structure {
    StructureBuilder::new("ZnO", Lattice::cubic(4.0).unwrap())
        .site(
            Site::new("Zn1", "Zn", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap(),
        )
        .site(
            Site::new("O1", "O", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap(),
        )
        .build()
        .unwrap()
}

#[test]
fn orderings_round_occupancies_and_collapse_translation_duplicates() {
    let structure = zno_disordered();
    let options = OrderingOptions {
        supercell: [2, 1, 1],
        max_orderings: 32,
        ..OrderingOptions::default()
    };
    let first = orderings(&structure, &options).unwrap();
    let second = orderings(&structure, &options).unwrap();
    assert_eq!(first, second);
    assert_eq!(first.len(), 1);
    let ordering = &first[0];
    assert_eq!(ordering.assignment.len(), 2);
    assert_eq!(
        ordering
            .assignment
            .iter()
            .filter(|species| species.as_str() == "Zn")
            .count(),
        1
    );
    assert!(ordering.energy.is_some());
}

#[test]
fn orderings_reject_bad_options_and_inconsistent_occupancies() {
    let structure = zno_disordered();
    let zero_cell = OrderingOptions {
        supercell: [0, 1, 1],
        ..OrderingOptions::default()
    };
    assert!(orderings(&structure, &zero_cell).is_err());
    let zero_limit = OrderingOptions {
        max_orderings: 0,
        ..OrderingOptions::default()
    };
    assert!(orderings(&structure, &zero_limit).is_err());
    let ordered = StructureBuilder::new("ordered", Lattice::cubic(4.0).unwrap())
        .site(Site::new("Zn1", "Zn", [0.0, 0.0, 0.0]).unwrap())
        .build()
        .unwrap();
    assert!(orderings(&ordered, &OrderingOptions::default()).is_err());
    let inconsistent = StructureBuilder::new("inconsistent", Lattice::cubic(4.0).unwrap())
        .site(
            Site::new("Zn1", "Zn", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.5)
                .unwrap(),
        )
        .site(
            Site::new("O1", "O", [0.0, 0.0, 0.0])
                .unwrap()
                .with_occupancy(0.3)
                .unwrap(),
        )
        .build()
        .unwrap();
    let options = OrderingOptions {
        supercell: [1, 1, 1],
        max_orderings: 8,
        ..OrderingOptions::default()
    };
    assert!(orderings(&inconsistent, &options).is_err());
}
