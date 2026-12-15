//! Prototype labels and substitution candidates against pymatgen (Task 24.11.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_generation::{
    PrototypeOptions, SubstitutionOptions, build_prototype, identify_prototype, prototype_library,
    prototype_names, substitution_candidates,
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
fn prototypes_and_substitutions_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/prototypes.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let mismatch_tolerance = reference.tolerance("mismatch").unwrap();
    let library = prototype_library().unwrap();
    let mut reference_labels = Vec::new();
    let mut verified_prototypes = 0usize;
    let mut verified_substitutions = 0usize;
    for case in &reference.cases {
        match case["kind"].as_str().unwrap() {
            "prototype" => {
                let label = case["label"].as_str().unwrap();
                reference_labels.push(label.to_owned());
                let entry = library
                    .iter()
                    .find(|prototype| prototype.label == label)
                    .unwrap_or_else(|| panic!("prototype {label} missing from the library"));
                assert_eq!(entry.name, case["name"].as_str().unwrap());
                assert_eq!(
                    entry.space_group,
                    case["space_group"].as_u64().unwrap() as u32
                );
                let pymatgen = case["pymatgen_labels"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|value| value.as_str().unwrap())
                    .collect::<Vec<_>>();
                assert!(
                    pymatgen.contains(&label),
                    "{label}: pymatgen matched {pymatgen:?}"
                );
                let structure = build_prototype(label, &PrototypeOptions::default()).unwrap();
                let identification =
                    identify_prototype(&structure, &PrototypeOptions::default()).unwrap();
                assert_eq!(
                    identification.label.as_deref(),
                    Some(label),
                    "{label}: identify returned {identification:?}"
                );
                let _ = record(Measurement::new(
                    "identify_prototype",
                    label,
                    "L2",
                    "pymatgen 2026.10.24 AflowPrototypeMatcher",
                    "label_match",
                    0.0,
                    0.0,
                ));
                verified_prototypes += 1;
            }
            "substitution" => {
                let label = case["prototype"].as_str().unwrap();
                let tolerance = case["tolerance"].as_f64().unwrap();
                let structure = build_prototype(label, &PrototypeOptions::default()).unwrap();
                let candidates = substitution_candidates(
                    &structure,
                    &SubstitutionOptions {
                        radius_tolerance: tolerance,
                        same_charge: true,
                        limit: 1000,
                    },
                )
                .unwrap();
                let expected = case["candidates"].as_array().unwrap();
                assert_eq!(
                    candidates.len(),
                    expected.len(),
                    "{label} at {tolerance}: candidate count"
                );
                let mut worst = 0.0_f64;
                for (actual, expected) in candidates.iter().zip(expected) {
                    assert_eq!(actual.from, expected["from"].as_str().unwrap());
                    assert_eq!(actual.to, expected["to"].as_str().unwrap());
                    assert_eq!(
                        actual.from_charge,
                        expected["from_charge"].as_i64().unwrap() as i32
                    );
                    assert_eq!(
                        actual.to_charge,
                        expected["to_charge"].as_i64().unwrap() as i32
                    );
                    let mismatch = expected["mismatch"].as_f64().unwrap();
                    let error = (actual.mismatch - mismatch).abs();
                    worst = worst.max(error);
                    assert!(
                        error <= mismatch_tolerance,
                        "{label}/{tolerance}: {actual:?} vs {mismatch}"
                    );
                }
                let _ = record(Measurement::new(
                    "substitution_candidates",
                    format!("{label}@{tolerance}"),
                    "L2",
                    "pymatgen 2026.10.24 SubstitutionPredictor",
                    "mismatch_max_abs",
                    worst,
                    mismatch_tolerance,
                ));
                verified_substitutions += 1;
            }
            other => panic!("unknown case kind {other}"),
        }
    }
    assert_eq!(reference_labels, prototype_names().unwrap());
    assert_eq!(verified_prototypes, 19);
    assert_eq!(verified_substitutions, 8);
}
