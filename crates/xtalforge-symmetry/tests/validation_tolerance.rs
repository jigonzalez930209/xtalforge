//! Tolerance ladders and diagnostics against spglib (Task 24.3.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{
    DEFAULT_LADDER, SpaceGroup, diagnose, tolerance_ladder, tolerance_samples,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn tolerance_ladders_and_diagnostics_match_spglib() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/tolerance.json")).unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let n_atoms = structure.p1().unwrap().n_atoms();
        let check_diagnostics = n_atoms <= 64;
        let samples = tolerance_samples(&structure, &DEFAULT_LADDER).unwrap();
        let expected = case["samples"].as_array().unwrap();
        if samples.len() != expected.len() {
            failures.push(format!(
                "{file}: {} samples, expected {}",
                samples.len(),
                expected.len()
            ));
            continue;
        }
        let mut expected_ranges: Vec<(f64, f64, u32, u32)> = Vec::new();
        for (sample, expected) in samples.iter().zip(expected) {
            let number = expected["number"].as_u64().unwrap() as u32;
            let hall = expected["hall_number"].as_u64().unwrap() as u32;
            if sample.number != number || sample.hall_number != hall {
                failures.push(format!(
                    "{file} at {:.0e}: detected {}/{}, expected {number}/{hall}",
                    sample.symprec, sample.number, sample.hall_number
                ));
            }
            if number != 0 && check_diagnostics {
                let group = SpaceGroup::from_hall_number(hall).unwrap();
                let diagnostics = diagnose(&structure, &group).unwrap();
                let reference = expected["max_displacement_A"].as_f64().unwrap();
                let error = (diagnostics.max_displacement - reference).abs();
                worst = worst.max(error);
                if error > 1e-3 {
                    failures.push(format!(
                        "{file} at {:.0e}: displacement {:.6e}, expected {:.6e}",
                        sample.symprec, diagnostics.max_displacement, reference
                    ));
                }
            }
            let min = expected["symprec"].as_f64().unwrap();
            if let Some(last) = expected_ranges.last_mut()
                && last.3 == hall
            {
                last.1 = min;
            } else {
                expected_ranges.push((min, min, number, hall));
            }
        }
        let ranges = tolerance_ladder(&structure, &DEFAULT_LADDER).unwrap();
        let actual_ranges = ranges
            .iter()
            .map(|range| (range.min, range.max, range.number, range.hall_number))
            .collect::<Vec<_>>();
        if actual_ranges != expected_ranges {
            failures.push(format!(
                "{file}: ranges {actual_ranges:?}, expected {expected_ranges:?}"
            ));
        }
    }
    let _ = record(Measurement::new(
        "tolerance_ladder",
        "corpus",
        "L2",
        "spglib 2.8.0",
        "max_displacement_error_A",
        worst,
        1e-3,
    ));
    assert!(
        failures.is_empty(),
        "{} tolerance checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(worst <= 1e-3, "worst diagnose error is {worst}");
}
