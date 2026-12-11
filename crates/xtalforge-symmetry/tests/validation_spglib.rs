//! Space-group detection against committed spglib datasets (Task 24.3.1).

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
fn detection_matches_every_committed_spglib_dataset() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/spglib_datasets.json"))
            .expect("load the spglib reference");
    reference.verify_inputs(&repository).expect("input digests");
    assert_eq!(
        reference.tool_versions.get("spglib").map(String::as_str),
        Some("2.8.0")
    );
    let tolerance = reference.tolerance("position_A").unwrap();
    assert_eq!(tolerance, 1e-6);
    let mut measured = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let dataset = detect_symmetry(
            &structure,
            SymmetryOptions {
                symprec: 1e-3,
                ..SymmetryOptions::default()
            },
        )
        .unwrap_or_else(|error| panic!("{file}: {error}"));
        let expected_number = case["number"].as_u64().unwrap() as u32;
        let expected_hall = case["hall_number"].as_u64().unwrap() as u32;
        let expected_operations = case["n_operations"].as_u64().unwrap() as usize;
        let expected_wyckoffs = case["wyckoffs"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_str().unwrap().chars().next().unwrap())
            .collect::<Vec<_>>();
        let expected_sites = case["site_symmetry_symbols"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_str().unwrap().to_owned())
            .collect::<Vec<_>>();
        let mut case_failure = None;
        if dataset.number != expected_number {
            case_failure = Some(format!("number {} != {expected_number}", dataset.number));
        } else if dataset.hall_number != expected_hall {
            case_failure = Some(format!("Hall {} != {expected_hall}", dataset.hall_number));
        } else if dataset.operations.len() != expected_operations {
            case_failure = Some(format!(
                "operations {} != {expected_operations}",
                dataset.operations.len()
            ));
        } else if dataset.wyckoffs != expected_wyckoffs {
            case_failure = Some(format!(
                "Wyckoff {:?} != {expected_wyckoffs:?}",
                dataset.wyckoffs
            ));
        } else if dataset.site_symmetry_symbols != expected_sites {
            case_failure = Some(format!(
                "site symmetry {:?} != {expected_sites:?}",
                dataset.site_symmetry_symbols
            ));
        }
        let failure = case_failure;
        if failure.is_some() {
            measured = 1.0;
        }
        let _ = record(Measurement::new(
            "detect_symmetry",
            file,
            "L2",
            "spglib 2.8.0",
            "dataset_exact",
            if failure.is_some() { 1.0 } else { 0.0 },
            0.5,
        ));
        assert!(failure.is_none(), "{file}: {}", failure.unwrap());
    }
    assert!(measured <= 0.5, "at least one dataset differed");
}
