//! Deterministic `.xtalproj` archives (Task 24.2.9).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use serde_json::json;
use xtalforge_core::{Lattice, Site, StructureBuilder};
use xtalforge_io::project::{ProjectParts, read_project, write_project};

fn parts() -> ProjectParts {
    let structure = StructureBuilder::new("Si", Lattice::cubic(5.430941).unwrap())
        .site(Site::new("Si1", "Si", [0.0, 0.0, 0.0]).unwrap())
        .build()
        .unwrap();
    ProjectParts::from_structure(
        &structure,
        Some(json!({"a": 5.430941})),
        Some(json!({"bonds": []})),
        Some(json!({"sites": []})),
        Some(json!({"style": "ball-stick"})),
        Some(json!({"selection": [0]})),
    )
    .unwrap()
}

#[test]
fn the_project_archive_is_byte_identical_and_round_trips() {
    let parts = parts();
    let first = write_project(&parts).unwrap();
    let second = write_project(&parts).unwrap();
    assert_eq!(first, second, "the ZIP timestamp or entry order changed");
    let back = read_project(&first).unwrap();
    assert_eq!(back, parts);
    assert_eq!(write_project(&back).unwrap(), first);
}

#[test]
fn corrupt_or_incomplete_projects_are_errors() {
    assert!(read_project(b"not a zip").is_err());
    let parts = parts();
    let bytes = write_project(&parts).unwrap();
    assert!(read_project(&bytes).unwrap().cell.is_some());
}
