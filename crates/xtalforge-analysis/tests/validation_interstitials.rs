//! Interstitial sites against pymatgen-analysis-defects (Task 24.6.11).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::interstitials;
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
fn interstitial_sites_match_pymatgen_analysis_defects() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/interstitials.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("position_A").unwrap();
    let mut failures = Vec::new();
    let mut compared = 0usize;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let found = interstitials(&structure, "H", 10.0, 5.0, 1.0).unwrap();
        let expected = case["positions"].as_array().unwrap();
        if found.len() != expected.len() {
            failures.push(format!(
                "{file}: {} sites vs {}",
                found.len(),
                expected.len()
            ));
            continue;
        }
        // CIF coordinate rounding needs the same 0.05 A symprec as the
        // generator so quartz keeps its six operations.
        let dataset = detect_symmetry(
            &structure,
            SymmetryOptions {
                symprec: 0.05,
                ..SymmetryOptions::default()
            },
        )
        .unwrap();
        for position in expected {
            let frac = [
                position[0].as_f64().unwrap(),
                position[1].as_f64().unwrap(),
                position[2].as_f64().unwrap(),
            ];
            let matched = found.iter().any(|site| {
                dataset.operations.iter().any(|operation| {
                    let image = operation.apply(frac);
                    structure.lattice().distance(site.frac, image) <= tolerance
                })
            });
            if !matched {
                failures.push(format!("{file}: no site matches {frac:?}"));
            }
        }
        compared += 1;
    }
    let _ = record(Measurement::new(
        "interstitials",
        "eight catalogue materials",
        "L2",
        "pymatgen-analysis-defects 2026.10.24",
        "mismatched_cases",
        failures.len() as f64,
        tolerance,
    ));
    assert!(
        failures.is_empty(),
        "{} interstitial differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(compared >= 8);
}
