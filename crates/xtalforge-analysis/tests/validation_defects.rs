//! Symmetry-distinct vacancy and substitution sites (Task 24.6.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_analysis::{substitutions, vacancies};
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
fn vacancy_and_substitution_counts_match_spglib_orbits() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/defects.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("orbits_exact").unwrap();
    let mut failures = Vec::new();
    let mut compared = 0usize;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let expected = case["orbits"]
            .as_object()
            .unwrap()
            .iter()
            .map(|(element, count)| (element.clone(), count.as_u64().unwrap() as usize))
            .collect::<BTreeMap<_, _>>();
        let found = vacancies(&structure, 8.0).unwrap();
        let mut actual = BTreeMap::new();
        for defect in &found {
            let element = defect.original.clone().unwrap_or_default();
            *actual.entry(element).or_insert(0) += 1;
        }
        if actual != expected {
            failures.push(format!("{file}: vacancies {actual:?} vs {expected:?}"));
        }
        let target = if expected.contains_key("H") {
            "He"
        } else {
            "H"
        };
        let expected_substitutions = expected
            .iter()
            .filter(|(element, _)| element.as_str() != target)
            .map(|(_, count)| *count)
            .sum::<usize>();
        let found_substitutions = substitutions(&structure, target, 8.0).unwrap();
        if found_substitutions.len() != expected_substitutions {
            failures.push(format!(
                "{file}: substitutions {} vs {expected_substitutions}",
                found_substitutions.len()
            ));
        }
        compared += 1;
    }
    let _ = record(Measurement::new(
        "point_defects",
        "35 catalogue materials",
        "L2",
        "pymatgen 2026.10.24 and spglib 2.8.0 orbits",
        "mismatched_materials",
        failures.len() as f64,
        tolerance,
    ));
    assert!(
        failures.is_empty(),
        "{} defect differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(compared >= 30);
}
