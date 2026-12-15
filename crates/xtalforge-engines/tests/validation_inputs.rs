//! Engine input-set validation against pymatgen, ASE and real QE/LAMMPS
//! dry runs (Task 24.12.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use serde_json::Value;
use xtalforge_engines::input_set::{InputSetRequest, write_input_set};
use xtalforge_io::read_cif;
use xtalforge_testkit::ReferenceFile;

const STRUCTURE: &str = include_str!("fixtures/input-sets/raspa-framework.cif");

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn string_set(value: &Value, key: &str) -> BTreeSet<String> {
    value[key].as_object().unwrap().keys().cloned().collect()
}

#[test]
fn engine_inputs_match_parsers_and_real_program_dry_runs() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/engine_inputs.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let structure = read_cif(STRUCTURE).unwrap();
    let mut cases = 0usize;
    let mut dry_runs = 0usize;
    let mut vasp_cases = 0usize;
    for case in &reference.cases {
        let preset = case["preset"].as_str().unwrap();
        let overrides = case["overrides"].as_object().cloned().unwrap_or_default();
        let request = InputSetRequest {
            preset: preset.to_owned(),
            overrides,
        };
        let summary = write_input_set(&structure, &request).unwrap();
        let expected = case["files"].as_array().unwrap();
        assert_eq!(summary.files.len(), expected.len(), "{preset}: file count");
        for (actual, expected) in summary.files.iter().zip(expected) {
            assert_eq!(
                actual.name,
                expected["name"].as_str().unwrap(),
                "{preset}: file name"
            );
            assert_eq!(
                actual.text,
                expected["text"].as_str().unwrap(),
                "{preset}/{}: generated text differs from the reference",
                actual.name
            );
        }
        for check in case["checks"].as_array().unwrap() {
            let wanted = check["file"].as_str().unwrap();
            let needle = check["contains"].as_str().unwrap();
            let actual = summary
                .files
                .iter()
                .find(|file| file.name == wanted)
                .unwrap_or_else(|| panic!("{preset}: missing file {wanted}"));
            assert!(
                actual.text.contains(needle),
                "{preset}/{wanted}: expected {needle:?} in output"
            );
        }
        if let Some(dry_run) = case["dry_run"].as_object() {
            assert_eq!(
                dry_run["exit"].as_i64(),
                Some(0),
                "{preset}: dry-run exit code"
            );
            assert_eq!(
                dry_run["job_done"].as_bool(),
                Some(true),
                "{preset}: dry-run marker"
            );
            dry_runs += 1;
        }
        if let Some(reference) = case["vasp_reference"].as_object() {
            let matching = string_set(&Value::Object(reference.clone()), "matching_keys");
            let different = string_set(&Value::Object(reference.clone()), "different_keys");
            let extra = reference["extra_keys"]
                .as_array()
                .unwrap()
                .iter()
                .map(|value| value.as_str().unwrap().to_owned())
                .collect::<BTreeSet<_>>();
            let set_name = reference["set"].as_str().unwrap();
            if set_name == "MPRelaxSet" {
                for key in [
                    "ENCUT", "IBRION", "ISIF", "ISPIN", "LORBIT", "LWAVE", "NELM", "PREC", "SIGMA",
                ] {
                    assert!(matching.contains(key), "{set_name}: {key} should match");
                }
                for key in ["ALGO", "EDIFF", "ISMEAR", "NSW", "MAGMOM"] {
                    assert!(
                        different.contains(key),
                        "{set_name}: {key} difference missing"
                    );
                }
            } else {
                assert_eq!(set_name, "MPStaticSet");
                for key in ["ISPIN", "LCHARG", "LORBIT", "NELM", "NSW", "PREC", "SIGMA"] {
                    assert!(matching.contains(key), "{set_name}: {key} should match");
                }
                for key in [
                    "ALGO", "EDIFF", "ENCUT", "ISMEAR", "LREAL", "LWAVE", "MAGMOM",
                ] {
                    assert!(
                        different.contains(key),
                        "{set_name}: {key} difference missing"
                    );
                }
            }
            assert!(
                !extra.is_empty(),
                "{set_name}: extra generated keys missing"
            );
            assert_eq!(reference["pymatgen_kpoints"].as_array().unwrap().len(), 3);
            vasp_cases += 1;
        }
        cases += 1;
    }
    assert_eq!(cases, 15);
    assert_eq!(vasp_cases, 2);
    assert_eq!(dry_runs, 3);
}
