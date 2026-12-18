//! Every generated Hall setting detected back (Task 24.1.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{SpaceGroup, SymmetryOptions, detect_symmetry, standardize};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn every_committed_hall_setting_is_detected_back() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/hall_settings.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let operations =
        ReferenceFile::load(repository.join("tests/reference/symmetry/hall_operations.json"))
            .unwrap();
    let symbols = operations
        .cases
        .iter()
        .filter_map(|case| {
            Some((
                case["hall_number"].as_u64()?,
                (
                    case["international"].as_str()?.to_owned(),
                    case["choice"].as_str()?.to_owned(),
                    case["pointgroup"].as_str()?.to_owned(),
                ),
            ))
        })
        .collect::<std::collections::BTreeMap<_, _>>();
    assert_eq!(
        reference.tool_versions.get("spglib").map(String::as_str),
        Some("2.8.0")
    );
    let requested = reference
        .cases
        .iter()
        .filter_map(|case| {
            case.get("requested_hall")
                .and_then(|value| value.as_u64())
                .or_else(|| case.get("hall_number").and_then(|value| value.as_u64()))
        })
        .collect::<std::collections::BTreeSet<_>>();
    assert!(reference.cases.len() >= 520);
    assert!(requested.len() >= 520);
    let mut failures = Vec::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let expected_number = case["number"].as_u64().unwrap() as u32;
        let expected_hall = case["hall_number"].as_u64().unwrap() as u32;
        let expected_operations = case["n_operations"].as_u64().unwrap() as usize;
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let p1 = structure.p1().unwrap();
        if let Some(requested) = case.get("requested_hall").and_then(|value| value.as_u64()) {
            let group = SpaceGroup::from_hall_number(requested as u32).unwrap();
            for operation in &group.operations {
                for atom in &p1.atoms {
                    let mapped = operation.apply(atom.frac);
                    let matched = p1.atoms.iter().any(|other| {
                        other.element == atom.element
                            && p1.lattice.distance(other.frac, mapped) <= 1e-4
                    });
                    if !matched {
                        failures.push(format!(
                            "{file}: requested Hall {requested} operation {:?} does not map {}",
                            operation.rotation(),
                            atom.element
                        ));
                        break;
                    }
                }
            }
        }
        let Some((expected_symbol, expected_choice, expected_pointgroup)) =
            symbols.get(&u64::from(expected_hall))
        else {
            failures.push(format!("{file}: Hall {expected_hall} has no spglib symbol"));
            continue;
        };
        for symprec in [1e-5, 1e-3, 1e-2, 1e-1] {
            let dataset = detect_symmetry(
                &structure,
                SymmetryOptions {
                    symprec,
                    ..SymmetryOptions::default()
                },
            )
            .unwrap();
            let passed = dataset.number == expected_number
                && dataset.hall_number == expected_hall
                && dataset.operations.len() == expected_operations
                && dataset.hm_symbol.replace(' ', "") == expected_symbol.replace(' ', "")
                && dataset.choice == *expected_choice
                && dataset.point_group == *expected_pointgroup;
            let _ = record(Measurement::new(
                "spacegroup",
                format!("{file}@{symprec}"),
                "L2",
                "spglib 2.8.0",
                "hall_setting_exact",
                if passed { 0.0 } else { 1.0 },
                0.5,
            ));
            if !passed {
                failures.push(format!(
                    "{file}@{symprec}: got {} / Hall {} / {} ops / {} {} {}, expected {expected_number} / Hall {expected_hall} / {expected_operations} ops / {expected_symbol} {expected_choice} {expected_pointgroup}",
                    dataset.number,
                    dataset.hall_number,
                    dataset.operations.len(),
                    dataset.hm_symbol,
                    dataset.choice,
                    dataset.point_group
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} settings differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn every_hall_setting_standardizes_to_the_spglib_cell() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/hall_settings.json"))
            .unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let expected_number = case["std_number"].as_u64().unwrap() as u32;
        let expected_atoms = case["std_n_atoms"].as_u64().unwrap() as usize;
        let expected_volume = case["std_volume"].as_f64().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let result = standardize(
            &structure,
            SymmetryOptions {
                symprec: 1e-5,
                ..SymmetryOptions::default()
            },
        )
        .unwrap();
        let p1 = result.structure.p1().unwrap();
        let volume = p1.lattice.volume();
        let volume_error = (volume - expected_volume).abs() / expected_volume;
        let mut expected_cell = [[0.0; 3]; 3];
        for row in 0..3 {
            for column in 0..3 {
                expected_cell[row][column] = case["std_lattice"][row][column].as_f64().unwrap();
            }
        }
        let expected_lattice = xtalforge_core::Lattice::new(expected_cell).unwrap();
        let actual_lattice = p1.lattice;
        let mut actual_parameters = actual_lattice.parameters();
        let mut expected_parameters = expected_lattice.parameters();
        actual_parameters[..3].sort_by(f64::total_cmp);
        expected_parameters[..3].sort_by(f64::total_cmp);
        actual_parameters[3..].sort_by(f64::total_cmp);
        expected_parameters[3..].sort_by(f64::total_cmp);
        let parameter_error = actual_parameters
            .iter()
            .zip(&expected_parameters)
            .map(|(actual, expected)| (actual - expected).abs())
            .fold(0.0, f64::max);
        let passed = result.dataset.number == expected_number
            && p1.n_atoms() == expected_atoms
            && volume_error <= 1e-6
            && parameter_error <= 1e-6;
        if !passed {
            worst = 1.0;
            failures.push(format!(
                "{file}: number {} / atoms {} / volume {volume_error:.3e} / parameter {parameter_error:.3e}",
                result.dataset.number,
                p1.n_atoms()
            ));
        }
    }
    assert!(worst <= 0.5, "at least one Hall standardization differs");
    assert!(
        failures.is_empty(),
        "{} Hall standardizations differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
