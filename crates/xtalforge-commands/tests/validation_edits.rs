//! Declarative edit commands and undo (Task 24.4.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_commands::{Document, MoveSites, Origin, SetElement};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};

fn silicon() -> Structure {
    StructureBuilder::new("Si", Lattice::cubic(5.430941).unwrap())
        .site(Site::new("Si1", "Si", [0.0, 0.0, 0.0]).unwrap())
        .site(Site::new("Si2", "Si", [0.25, 0.25, 0.25]).unwrap())
        .build()
        .unwrap()
}

fn expected() -> Structure {
    StructureBuilder::new("Si", Lattice::cubic(5.430941).unwrap())
        .site(Site::new("Si1", "Ge", [0.0, 0.0, 0.0]).unwrap())
        .site(Site::new("Si2", "Si", [0.3, 0.25, 0.25]).unwrap())
        .build()
        .unwrap()
}

#[test]
fn edit_commands_reach_the_expected_structure_and_undo_exactly() {
    let original = silicon();
    let mut document = Document::new(original.clone());
    document
        .apply(
            Box::new(SetElement::new(vec![0], "Ge").unwrap()),
            Origin::Script,
        )
        .unwrap();
    document
        .apply(
            Box::new(MoveSites::new(vec![(1, [0.3, 0.25, 0.25])])),
            Origin::Script,
        )
        .unwrap();
    assert_eq!(document.structure(), &expected());
    assert!(document.undo());
    assert!(document.undo());
    assert_eq!(document.structure(), &original);
    assert!(!document.undo());
    assert!(document.redo());
    assert!(document.redo());
    assert_eq!(document.structure(), &expected());
}

#[test]
fn invalid_edit_leaves_the_document_untouched() {
    let original = silicon();
    let mut document = Document::new(original.clone());
    assert!(
        document
            .apply(
                Box::new(MoveSites::new(vec![(9, [0.0, 0.0, 0.0])])),
                Origin::Script,
            )
            .is_err()
    );
    assert_eq!(document.structure(), &original);
    assert!(!document.undo());
}
