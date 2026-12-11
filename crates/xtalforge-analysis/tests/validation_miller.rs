//! Symmetrically distinct Miller indices against pymatgen (Task 24.6.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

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
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let mut actual = unique_miller_indices(&structure, 3, 1e-5).unwrap();
        let mut expected: Vec<f64> = case["d_spacings"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect();
        actual.sort_by(|left, right| left.d_spacing.total_cmp(&right.d_spacing));
        expected.sort_by(f64::total_cmp);
        let mut worst = 0.0_f64;
        let mut passed = actual.len() == expected.len();
        for (left, right) in actual.iter().zip(&expected) {
            worst = worst.max((left.d_spacing - right).abs());
        }
        passed &= worst <= tolerance;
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
                "{file}: {} vs {} indices, worst d {worst:.3e}",
                actual.len(),
                expected.len()
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{} Miller sets differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
