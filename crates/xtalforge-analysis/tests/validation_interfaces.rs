//! Interfaces against pymatgen ZSLGenerator and hand-built stacking references
//! (Task 24.6.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_analysis::{InterfaceOptions, lattice_matches, stack_slabs};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

type MatchKey = ([[i32; 2]; 2], [[i32; 2]; 2]);

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn matrix3(value: &serde_json::Value) -> [[f64; 3]; 3] {
    let rows = value.as_array().unwrap();
    let mut matrix = [[0.0; 3]; 3];
    for (row, values) in matrix.iter_mut().zip(rows) {
        for (entry, item) in row.iter_mut().zip(values.as_array().unwrap()) {
            *entry = item.as_f64().unwrap();
        }
    }
    matrix
}

fn matrix2(value: &serde_json::Value) -> [[i32; 2]; 2] {
    let rows = value.as_array().unwrap();
    let mut matrix = [[0; 2]; 2];
    for (row, values) in matrix.iter_mut().zip(rows) {
        for (entry, item) in row.iter_mut().zip(values.as_array().unwrap()) {
            *entry = item.as_i64().unwrap() as i32;
        }
    }
    matrix
}

fn slab_from_lattice(matrix: [[f64; 3]; 3]) -> Structure {
    StructureBuilder::new("slab", Lattice::new(matrix).unwrap())
        .site(Site::new("H1", "H", [0.0, 0.0, 0.0]).unwrap())
        .build()
        .unwrap()
}

fn relative_error(actual: f64, expected: f64) -> f64 {
    if expected == 0.0 {
        actual.abs()
    } else {
        ((actual - expected) / expected).abs()
    }
}

#[test]
fn lattice_matches_match_pymatgen_zsl() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/interfaces.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("relative").unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    let mut compared = 0usize;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let options = &case["options"];
        let options = InterfaceOptions {
            max_index: options["max_index"].as_i64().unwrap() as i32,
            max_area: options["max_area"].as_f64().unwrap(),
            area_ratio_tolerance: options["area_ratio_tolerance"].as_f64().unwrap(),
            length_tolerance: options["length_tolerance"].as_f64().unwrap(),
            angle_tolerance: options["angle_tolerance"].as_f64().unwrap(),
            angle_ratio_tolerance: options["angle_ratio_tolerance"].as_f64().unwrap(),
        };
        let film = slab_from_lattice(matrix3(&case["film_lattice"]));
        let substrate = slab_from_lattice(matrix3(&case["substrate_lattice"]));
        let actual = lattice_matches(&film, &substrate, &options).unwrap();
        let expected_rows = case["matches"].as_array().unwrap();
        let expected_count = case["n_matches"].as_u64().unwrap() as usize;
        if actual.len() != expected_count || expected_rows.len() != expected_count {
            let actual_keys: Vec<_> = actual
                .iter()
                .map(|entry| (entry.film_matrix, entry.substrate_matrix))
                .collect();
            let expected_keys: Vec<_> = expected_rows
                .iter()
                .map(|row| {
                    (
                        matrix2(&row["film_matrix"]),
                        matrix2(&row["substrate_matrix"]),
                    )
                })
                .collect();
            failures.push(format!(
                "{name}: {} matches vs {expected_count}; actual={actual_keys:?}; expected={expected_keys:?}",
                actual.len()
            ));
            continue;
        }
        let actual_map: BTreeMap<MatchKey, _> = actual
            .iter()
            .map(|entry| ((entry.film_matrix, entry.substrate_matrix), entry))
            .collect();
        if actual_map.len() != actual.len() {
            failures.push(format!(
                "{name}: duplicate transformation pair in actual matches"
            ));
        }
        for row in expected_rows {
            let key = (
                matrix2(&row["film_matrix"]),
                matrix2(&row["substrate_matrix"]),
            );
            let Some(found) = actual_map.get(&key) else {
                failures.push(format!("{name}: missing match {:?}", key));
                continue;
            };
            let expected_area = row["area"].as_f64().unwrap();
            let expected_strain = row["strain"].as_f64().unwrap();
            let expected_angle = row["angle_mismatch"].as_f64().unwrap();
            for (label, actual_value, expected_value) in [
                ("area", found.area, expected_area),
                ("strain", found.strain, expected_strain),
                ("angle", found.angle_mismatch, expected_angle),
                (
                    "film_length_0",
                    (found.film_vectors[0][0].powi(2) + found.film_vectors[0][1].powi(2)).sqrt(),
                    row["film_lengths"][0].as_f64().unwrap(),
                ),
                (
                    "film_length_1",
                    (found.film_vectors[1][0].powi(2) + found.film_vectors[1][1].powi(2)).sqrt(),
                    row["film_lengths"][1].as_f64().unwrap(),
                ),
                (
                    "substrate_length_0",
                    (found.substrate_vectors[0][0].powi(2) + found.substrate_vectors[0][1].powi(2))
                        .sqrt(),
                    row["substrate_lengths"][0].as_f64().unwrap(),
                ),
                (
                    "substrate_length_1",
                    (found.substrate_vectors[1][0].powi(2) + found.substrate_vectors[1][1].powi(2))
                        .sqrt(),
                    row["substrate_lengths"][1].as_f64().unwrap(),
                ),
            ] {
                let error = relative_error(actual_value, expected_value);
                worst = worst.max(error);
                if error > tolerance {
                    failures.push(format!(
                        "{name} {label}: {actual_value} vs {expected_value}"
                    ));
                }
            }
        }
        compared += 1;
    }
    let _ = record(Measurement::new(
        "lattice_matches",
        "square, rectangular, hexagonal and tilted 2D cells",
        "L2",
        "pymatgen 2026.10.24 ZSLGenerator",
        "max_relative_error",
        worst,
        tolerance,
    ));
    assert!(
        failures.is_empty(),
        "{} interface differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(compared >= 5);
}

fn slab(a: f64, b: f64, c: f64, sites: &[(&str, [f64; 3])]) -> Structure {
    let mut builder = StructureBuilder::new("slab", Lattice::orthorhombic(a, b, c).unwrap());
    for (label, frac) in sites {
        builder = builder.site(Site::new(*label, "Si", *frac).unwrap());
    }
    builder.build().unwrap()
}

#[test]
fn stack_slabs_matches_hand_built_distance_and_registry() {
    let substrate = slab(
        4.0,
        4.0,
        20.0,
        &[("S1", [0.0, 0.0, 0.25]), ("S2", [0.5, 0.5, 0.5])],
    );
    let film = slab(
        4.08,
        4.0,
        8.0,
        &[("F1", [0.25, 0.25, 0.25]), ("F2", [0.75, 0.75, 0.75])],
    );
    let stacked = stack_slabs(&film, &substrate, 2.0, [0.25, 0.0, 0.0], 15.0).unwrap();
    assert!((stacked.strain - 0.02).abs() < 1e-12);
    let matrix = stacked.structure.lattice().matrix();
    assert!((matrix[2][0]).abs() < 1e-12);
    assert!((matrix[2][1]).abs() < 1e-12);
    assert!((matrix[2][2] - 26.0).abs() < 1e-12);
    let sites = stacked.structure.p1().unwrap();
    let by_label: BTreeMap<&str, [f64; 3]> = sites
        .atoms
        .iter()
        .map(|atom| {
            (
                atom.label.as_str(),
                stacked.structure.lattice().to_cart(atom.frac),
            )
        })
        .collect();
    let near = |first: [f64; 3], second: [f64; 3]| {
        first
            .iter()
            .zip(second.iter())
            .all(|(left, right)| (left - right).abs() < 1e-9)
    };
    assert!(near(by_label["S1"], [0.0, 0.0, 0.0]));
    assert!(near(by_label["S2"], [2.0, 2.0, 5.0]));
    assert!(near(by_label["F1"], [2.0, 1.0, 7.0]));
    assert!(near(by_label["F2"], [0.0, 3.0, 11.0]));
    let substrate_top = 5.0_f64;
    let film_bottom = 7.0_f64;
    assert!((film_bottom - substrate_top - 2.0).abs() < 1e-12);
    assert!((26.0_f64 - 11.0 - 15.0).abs() < 1e-12);
    let unshifted = stack_slabs(&film, &substrate, 2.0, [0.0; 3], 15.0).unwrap();
    let unshifted_p1 = unshifted.structure.p1().unwrap();
    let original = unshifted_p1
        .atoms
        .iter()
        .find(|atom| atom.label == "F1")
        .unwrap();
    let shifted = sites.atoms.iter().find(|atom| atom.label == "F1").unwrap();
    let delta = [
        shifted.frac[0] - original.frac[0],
        shifted.frac[1] - original.frac[1],
        shifted.frac[2] - original.frac[2],
    ];
    let wrap = |value: f64| {
        let wrapped = value.rem_euclid(1.0);
        if (wrapped - 1.0).abs() < 1e-9 {
            0.0
        } else {
            wrapped
        }
    };
    assert!((wrap(delta[0]) - 0.25).abs() < 1e-9);
    assert!(wrap(delta[1]).abs() < 1e-9);
    assert!(delta[2].abs() < 1e-9);
}
