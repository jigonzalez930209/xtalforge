//! Standardization and primitive cells against spglib (Task 24.3.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{SymmetryOptions, primitive_cell};
use xtalforge_testkit::{Measurement, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn primitive_cells_match_spglib_volume_and_atoms() {
    let repository = root();
    let materials: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(repository.join("tests/materials/materials.json")).unwrap(),
    )
    .unwrap();
    let mut failures = Vec::new();
    for material in materials["materials"].as_array().unwrap() {
        let slug = material["slug"].as_str().unwrap();
        let source =
            std::fs::read_to_string(repository.join(material["file"].as_str().unwrap())).unwrap();
        let structure = read_cif(&source).unwrap();
        for (kind, expected, actual) in [(
            "primitive",
            repository.join(format!("tests/materials/variants/{slug}/primitive.cif")),
            primitive_cell(&structure, SymmetryOptions::default())
                .unwrap()
                .structure,
        )] {
            let expected_text = std::fs::read_to_string(&expected)
                .unwrap_or_else(|error| panic!("{slug}/{kind}: {error}"));
            let expected_structure =
                read_cif(&expected_text).unwrap_or_else(|error| panic!("{slug}/{kind}: {error}"));
            let expected_volume = expected_structure.lattice().volume();
            let actual_volume = actual.lattice().volume();
            let volume_error = ((actual_volume - expected_volume) / expected_volume).abs();
            let atoms_ok =
                actual.p1().unwrap().n_atoms() == expected_structure.p1().unwrap().n_atoms();
            let passed = volume_error <= 1e-6 && atoms_ok;
            let _ = record(Measurement::new(
                "standardize",
                format!("{slug}/{kind}"),
                "L2",
                "spglib 2.8.0",
                "volume_relative",
                volume_error,
                1e-6,
            ));
            if !passed {
                failures.push(format!(
                    "{slug}/{kind}: volume {volume_error:.3e}, atoms {atoms_ok}"
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} standardizations differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
