//! Symmetrically distinct Miller indices against pymatgen (Task 24.6.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_analysis::unique_miller_indices;
use xtalforge_io::read_cif;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn miller_indices_match_pymatgen_up_to_three() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/miller.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("d_spacing_A").unwrap();
    let mut failures = Vec::new();
    let mut compared = 0usize;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let actual = unique_miller_indices(&structure, 3, 0.01).unwrap();
        let actual_map: BTreeMap<[i32; 3], f64> = actual
            .iter()
            .map(|entry| (entry.hkl, entry.d_spacing))
            .collect();
        let indices = case["indices"].as_array().unwrap();
        let spacings = case["d_spacings"].as_array().unwrap();
        let mut expected_map = BTreeMap::new();
        for (index, spacing) in indices.iter().zip(spacings) {
            let hkl = [
                index[0].as_i64().unwrap() as i32,
                index[1].as_i64().unwrap() as i32,
                index[2].as_i64().unwrap() as i32,
            ];
            expected_map.insert(hkl, spacing.as_f64().unwrap());
        }
        let same_set = actual_map.len() == expected_map.len()
            && expected_map.keys().all(|hkl| actual_map.contains_key(hkl));
        let mut worst = 0.0_f64;
        if same_set {
            for (hkl, expected) in &expected_map {
                worst = worst.max((actual_map[hkl] - expected).abs());
            }
        }
        let passed = same_set && worst <= tolerance;
        let _ = record(Measurement::new(
            "unique_miller_indices",
            file,
            "L2",
            "pymatgen 2026.10.24",
            "max_d_spacing_A",
            worst,
            tolerance,
        ));
        if !passed {
            failures.push(format!(
                "{file}: {} vs {} indices, set_equal={same_set}, worst d {worst:.3e}",
                actual_map.len(),
                expected_map.len()
            ));
        }
        compared += 1;
    }
    assert!(
        failures.is_empty(),
        "{} Miller sets differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(compared >= 35);
}
