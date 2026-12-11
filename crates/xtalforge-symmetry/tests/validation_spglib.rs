//! Full space-group datasets against spglib at four tolerances (Task 24.3.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::element_info;
use xtalforge_io::read_cif;
use xtalforge_symmetry::{SymmetryDataset, SymmetryOptions, detect_symmetry};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn std_atoms(dataset: &SymmetryDataset) -> Vec<(String, [f64; 3])> {
    let mut atoms = dataset
        .std_elements
        .iter()
        .cloned()
        .zip(dataset.std_positions.iter().copied())
        .collect::<Vec<_>>();
    atoms.sort_by(|left, right| {
        left.0
            .cmp(&right.0)
            .then_with(|| left.1[0].total_cmp(&right.1[0]))
            .then_with(|| left.1[1].total_cmp(&right.1[1]))
            .then_with(|| left.1[2].total_cmp(&right.1[2]))
    });
    atoms
}

fn expected_std(case: &serde_json::Value) -> Vec<(String, [f64; 3])> {
    let positions = case["std_positions"].as_array().unwrap();
    let types = case["std_types"].as_array().unwrap();
    let mut atoms = positions
        .iter()
        .zip(types)
        .map(|(position, number)| {
            let symbol = element_info(&number.as_u64().unwrap().to_string())
                .unwrap()
                .symbol;
            (
                symbol,
                [
                    position[0].as_f64().unwrap(),
                    position[1].as_f64().unwrap(),
                    position[2].as_f64().unwrap(),
                ],
            )
        })
        .collect::<Vec<_>>();
    atoms.sort_by(|left, right| {
        left.0
            .cmp(&right.0)
            .then_with(|| left.1[0].total_cmp(&right.1[0]))
            .then_with(|| left.1[1].total_cmp(&right.1[1]))
            .then_with(|| left.1[2].total_cmp(&right.1[2]))
    });
    atoms
}

fn map_input(case: &serde_json::Value, p1: &xtalforge_core::P1Cell) -> Vec<usize> {
    case["atoms"]
        .as_array()
        .unwrap()
        .iter()
        .map(|atom| {
            let element = atom["element"].as_str().unwrap();
            let frac = [
                atom["frac"][0].as_f64().unwrap(),
                atom["frac"][1].as_f64().unwrap(),
                atom["frac"][2].as_f64().unwrap(),
            ];
            p1.atoms
                .iter()
                .enumerate()
                .filter(|(_, candidate)| candidate.element == element)
                .min_by(|(_, left), (_, right)| {
                    p1.lattice
                        .distance(left.frac, frac)
                        .total_cmp(&p1.lattice.distance(right.frac, frac))
                })
                .map(|(index, _)| index)
                .unwrap()
        })
        .collect()
}

fn labels(values: &[usize]) -> Vec<usize> {
    let mut mapping = std::collections::BTreeMap::new();
    values
        .iter()
        .map(|value| {
            let next = mapping.len();
            *mapping.entry(*value).or_insert(next)
        })
        .collect()
}

fn metric(cell: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut metric = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            metric[row][column] = (0..3)
                .map(|axis| cell[row][axis] * cell[column][axis])
                .sum();
        }
    }
    metric
}

fn std_distances(cell: [[f64; 3]; 3], atoms: &[(String, [f64; 3])]) -> Vec<(String, String, f64)> {
    let lattice = xtalforge_core::Lattice::new(cell).unwrap();
    let mut pairs = Vec::new();
    for i in 0..atoms.len() {
        for j in (i + 1)..atoms.len() {
            let (first, second) = if atoms[i].0 <= atoms[j].0 {
                (atoms[i].0.clone(), atoms[j].0.clone())
            } else {
                (atoms[j].0.clone(), atoms[i].0.clone())
            };
            pairs.push((first, second, lattice.distance(atoms[i].1, atoms[j].1)));
        }
    }
    pairs.sort_by(|left, right| {
        left.0
            .cmp(&right.0)
            .then_with(|| left.1.cmp(&right.1))
            .then_with(|| left.2.total_cmp(&right.2))
    });
    pairs
}

#[test]
fn full_datasets_match_spglib_at_four_tolerances() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/spglib_datasets.json"))
            .expect("load the spglib reference");
    reference.verify_inputs(&repository).expect("input digests");
    let matrix_tolerance = reference.tolerance("matrix_absolute").unwrap();
    let position_tolerance = reference.tolerance("std_position_A").unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let symprec = case["symprec"].as_f64().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let dataset = detect_symmetry(
            &structure,
            SymmetryOptions {
                symprec,
                ..SymmetryOptions::default()
            },
        )
        .unwrap_or_else(|error| panic!("{file} at {symprec}: {error}"));
        let mut failure = None;
        if dataset.number != case["number"].as_u64().unwrap() as u32 {
            failure = Some(format!("number {}", dataset.number));
        } else if dataset.hall_number != case["hall_number"].as_u64().unwrap() as u32 {
            failure = Some(format!("Hall {}", dataset.hall_number));
        } else if dataset.hm_symbol.replace(' ', "")
            != case["international"].as_str().unwrap().replace(' ', "")
        {
            failure = Some(format!("international {}", dataset.hm_symbol));
        } else if dataset.choice != case["choice"].as_str().unwrap() {
            failure = Some(format!("choice {} != {}", dataset.choice, case["choice"]));
        } else if dataset.point_group != case["pointgroup"].as_str().unwrap() {
            failure = Some(format!("point group {}", dataset.point_group));
        } else if dataset.operations.len() != case["n_operations"].as_u64().unwrap() as usize {
            failure = Some(format!("operations {}", dataset.operations.len()));
        } else if let Some(failure_value) = {
            let p1 = structure.p1().unwrap();
            let mapping = map_input(case, &p1);
            let orbits = mapping
                .iter()
                .map(|index| dataset.orbits[*index])
                .collect::<Vec<_>>();
            let wyckoffs = mapping
                .iter()
                .map(|index| dataset.wyckoffs[*index])
                .collect::<Vec<_>>();
            let sites = mapping
                .iter()
                .map(|index| dataset.site_symmetry_symbols[*index].clone())
                .collect::<Vec<_>>();
            let expected_orbits = case["orbits"]
                .as_array()
                .unwrap()
                .iter()
                .map(|value| value.as_u64().unwrap() as usize)
                .collect::<Vec<_>>();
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
            if labels(&orbits) != labels(&expected_orbits) {
                Some(format!("orbits {orbits:?} != {expected_orbits:?}"))
            } else if wyckoffs != expected_wyckoffs {
                Some(format!("wyckoffs {wyckoffs:?} != {expected_wyckoffs:?}"))
            } else if sites != expected_sites {
                Some(format!("site symmetry {sites:?} != {expected_sites:?}"))
            } else {
                None
            }
        } {
            failure = Some(failure_value);
        } else {
            let expected_cell = {
                let mut cell = [[0.0; 3]; 3];
                for row in 0..3 {
                    for column in 0..3 {
                        cell[row][column] = case["std_lattice"][row][column].as_f64().unwrap();
                    }
                }
                cell
            };
            let actual_metric = metric(dataset.std_lattice);
            let expected_metric = metric(expected_cell);
            for row in 0..3 {
                for column in 0..3 {
                    if (actual_metric[row][column] - expected_metric[row][column]).abs()
                        > matrix_tolerance
                    {
                        failure = Some(format!("std metric [{row}][{column}]"));
                        break;
                    }
                }
                if failure.is_some() {
                    break;
                }
            }
        }
        if failure.is_none() {
            let actual = std_atoms(&dataset);
            let expected = expected_std(case);
            if actual.len() != expected.len() {
                failure = Some(format!("std atoms {} != {}", actual.len(), expected.len()));
            } else {
                let ours = std_distances(dataset.std_lattice, &actual);
                let reference = std_distances(
                    {
                        let mut cell = [[0.0; 3]; 3];
                        for row in 0..3 {
                            for column in 0..3 {
                                cell[row][column] =
                                    case["std_lattice"][row][column].as_f64().unwrap();
                            }
                        }
                        cell
                    },
                    &expected,
                );
                for (ours, reference) in ours.iter().zip(&reference) {
                    if ours.0 != reference.0
                        || ours.1 != reference.1
                        || (ours.2 - reference.2).abs() > position_tolerance
                    {
                        failure = Some(format!(
                            "std pair {}-{} {} != {}-{} {}",
                            ours.0, ours.1, ours.2, reference.0, reference.1, reference.2
                        ));
                        break;
                    }
                }
            }
        }
        let _ = record(Measurement::new(
            "detect_symmetry",
            format!("{file}@{symprec}"),
            "L2",
            "spglib 2.8.0",
            "dataset_exact",
            if failure.is_some() { 1.0 } else { 0.0 },
            0.5,
        ));
        if let Some(failure) = failure {
            worst = 1.0;
            failures.push(format!("{file}@{symprec}: {failure}"));
        }
    }
    assert!(worst <= 0.5, "at least one dataset differs");
    assert!(
        failures.is_empty(),
        "{} datasets differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
