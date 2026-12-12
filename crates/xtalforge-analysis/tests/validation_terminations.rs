//! Slab terminations against pymatgen (Task 24.6.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::slab_terminations;
use xtalforge_core::Structure;
use xtalforge_io::read_cif;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn top_elements(structure: &Structure) -> Vec<String> {
    let top = structure
        .sites()
        .iter()
        .map(|site| site.frac()[2])
        .fold(f64::NEG_INFINITY, f64::max);
    let mut elements = structure
        .sites()
        .iter()
        .filter(|site| (site.frac()[2] - top).abs() < 0.01)
        .map(|site| site.element().to_owned())
        .collect::<Vec<_>>();
    elements.sort();
    elements.dedup();
    elements
}

#[test]
fn termination_count_and_top_elements_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/terminations.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("terminations_exact").unwrap();
    let mut failures = Vec::new();
    let mut compared = 0usize;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let hkl = [
            case["hkl"][0].as_i64().unwrap() as i32,
            case["hkl"][1].as_i64().unwrap() as i32,
            case["hkl"][2].as_i64().unwrap() as i32,
        ];
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let report = slab_terminations(&structure, hkl, 4, 10.0, false).unwrap();
        let mut actual = report
            .terminations
            .iter()
            .map(|termination| top_elements(&termination.structure))
            .collect::<Vec<_>>();
        actual.sort();
        let expected = case["terminations"]
            .as_array()
            .unwrap()
            .iter()
            .map(|elements| {
                elements
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|element| element.as_str().unwrap().to_owned())
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        compared += 1;
        if report.n_terminations != case["n_terminations"].as_u64().unwrap() as usize
            || actual != expected
        {
            failures.push(format!(
                "{file} {hkl:?}: {} vs {} terminations, {:?} vs {:?}",
                report.n_terminations, case["n_terminations"], actual, expected
            ));
        }
    }
    let _ = record(Measurement::new(
        "slab_terminations",
        "cubic, tetragonal, hexagonal and trigonal surfaces",
        "L2",
        "pymatgen 2026.10.24 SlabGenerator",
        "mismatched_cases",
        failures.len() as f64,
        tolerance,
    ));
    assert!(
        failures.is_empty(),
        "{} termination differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(compared >= 11);
}
