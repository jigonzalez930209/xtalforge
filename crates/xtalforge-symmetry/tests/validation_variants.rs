//! Settings and perturbation variants of the catalogue (Task 24.1.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{SymmetryOptions, detect_symmetry};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn every_variant_keeps_its_recorded_invariants() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/variants.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let volume_tolerance = reference.tolerance("volume_relative").unwrap();
    assert!(reference.cases.len() >= 280);
    let mut failures = Vec::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let slug = case["slug"].as_str().unwrap();
        let kind = case["kind"].as_str().unwrap();
        let expected_atoms = case["n_atoms"].as_u64().unwrap() as usize;
        let expected_volume = case["volume"].as_f64().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let p1 = structure.p1().unwrap();
        let volume = structure.lattice().volume();
        let volume_error = (volume - expected_volume).abs() / expected_volume.max(1e-12);
        let atoms_ok = p1.n_atoms() == expected_atoms;
        let dataset = detect_symmetry(
            &structure,
            SymmetryOptions {
                symprec: 1e-5,
                ..SymmetryOptions::default()
            },
        )
        .unwrap_or_else(|error| panic!("{file}: {error}"));
        let expected = &case["expected"];
        let expected_number = expected["number"].as_u64().map(|value| value as u32);
        let expected_hall = expected["hall_number"].as_u64().map(|value| value as u32);
        let expected_symbol = expected["international"].as_str().unwrap_or_default();
        let expected_operations = expected["n_operations"].as_u64().unwrap_or(0) as usize;
        let symmetry_ok = expected_number == Some(dataset.number)
            && expected_hall == Some(dataset.hall_number)
            && dataset.hm_symbol.replace(' ', "") == expected_symbol.replace(' ', "")
            && dataset.operations.len() == expected_operations;
        let passed = atoms_ok && volume_error <= volume_tolerance && symmetry_ok;
        let _ = record(Measurement::new(
            "settings_variants",
            format!("{slug}/{kind}"),
            "L2",
            "gemmi/spglib 0.7.5/2.8.0",
            "volume_relative",
            volume_error,
            volume_tolerance,
        ));
        let _ = record(Measurement::new(
            "settings_variants",
            format!("{slug}/{kind}"),
            "L2",
            "gemmi/spglib 0.7.5/2.8.0",
            "atom_count_exact",
            if atoms_ok { 0.0 } else { 1.0 },
            0.5,
        ));
        let _ = record(Measurement::new(
            "settings_variants",
            format!("{slug}/{kind}"),
            "L2",
            "gemmi/spglib 0.7.5/2.8.0",
            "space_group_exact",
            if symmetry_ok { 0.0 } else { 1.0 },
            0.5,
        ));
        if !passed {
            failures.push(format!(
                "{file}: atoms {}/{} volume {volume_error:.3e} symmetry {} / Hall {} vs {expected_number:?} / {expected_hall:?}",
                p1.n_atoms(),
                expected_atoms,
                dataset.number,
                dataset.hall_number
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{} variants differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
