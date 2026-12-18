//! Layer groups and molecular point groups against pyxtal/pymatgen (Task 24.3.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::{Lattice, Site, StructureBuilder, SymOp};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{
    LayerGroup, LayerWyckoffPosition, detect_layer_symmetry, layer_groups, molecular_point_group,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn normalize(label: &str) -> String {
    label.replace([' ', '_'], "").to_ascii_lowercase()
}

fn operation_key(rotation: [[i32; 3]; 3], translation: [f64; 3]) -> String {
    let rotation = rotation
        .iter()
        .flatten()
        .map(ToString::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let translation = translation
        .iter()
        .map(|value| {
            let shifted = (value.rem_euclid(1.0) * 1e6).round() / 1e6;
            let shifted = if shifted >= 1.0 - 1e-4 || shifted.abs() < 1e-4 {
                0.0
            } else {
                shifted
            };
            format!("{shifted:.6}")
        })
        .collect::<Vec<_>>()
        .join(",");
    format!("{rotation}|{translation}")
}

fn fixture_operation(case: &serde_json::Value) -> String {
    let rotation = case["rotation"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_i64().unwrap() as i32)
        .collect::<Vec<_>>();
    let translation = case["translation"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| {
            let shifted = (value.as_f64().unwrap().rem_euclid(1.0) * 1e6).round() / 1e6;
            let shifted = if shifted >= 1.0 - 1e-4 || shifted.abs() < 1e-4 {
                0.0
            } else {
                shifted
            };
            format!("{shifted:.6}")
        })
        .collect::<Vec<_>>();
    format!(
        "{}|{}",
        rotation
            .iter()
            .map(ToString::to_string)
            .collect::<Vec<_>>()
            .join(","),
        translation.join(",")
    )
}

fn layer_lattice(bravais: &str) -> Lattice {
    match bravais {
        "hp" => Lattice::new([
            [4.0, 0.0, 0.0],
            [-2.0, 3.464_101_615_137_755, 0.0],
            [0.0, 0.0, 20.0],
        ])
        .unwrap(),
        "mp" => Lattice::new([
            [4.0, 0.0, 0.0],
            [
                5.0 * 100.0_f64.to_radians().cos(),
                5.0 * 100.0_f64.to_radians().sin(),
                0.0,
            ],
            [0.0, 0.0, 20.0],
        ])
        .unwrap(),
        "tp" => Lattice::new([[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 20.0]]).unwrap(),
        _ => Lattice::new([[4.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 20.0]]).unwrap(),
    }
}

fn generated_layer(group: &LayerGroup, case: &serde_json::Value) -> xtalforge_core::Structure {
    let lattice = layer_lattice(&group.bravais);
    let mut operations = Vec::new();
    for operation in case["operations"].as_array().unwrap() {
        let rotation = operation["rotation"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_i64().unwrap() as i32)
            .collect::<Vec<_>>();
        let translation = operation["translation"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect::<Vec<_>>();
        operations.push(
            SymOp::new(
                [
                    [rotation[0], rotation[1], rotation[2]],
                    [rotation[3], rotation[4], rotation[5]],
                    [rotation[6], rotation[7], rotation[8]],
                ],
                [translation[0], translation[1], translation[2]],
            )
            .unwrap(),
        );
    }
    let mut atoms: Vec<(String, [f64; 3])> = Vec::new();
    for (element, site) in [("C", [0.13, 0.27, 0.31]), ("N", [0.37, 0.11, 0.43])] {
        for operation in &operations {
            let image = operation.apply(site);
            let image = [
                image[0].rem_euclid(1.0),
                image[1].rem_euclid(1.0),
                image[2].rem_euclid(1.0),
            ];
            if !atoms.iter().any(|(existing, position)| {
                existing == element && lattice.distance(*position, image) < 1e-4
            }) {
                atoms.push((element.to_owned(), image));
            }
        }
    }
    let mut builder = StructureBuilder::new("layer", lattice).hall("P 1");
    for (index, (element, position)) in atoms.iter().enumerate() {
        builder = builder.site(Site::new(format!("{element}{index}"), element, *position).unwrap());
    }
    builder.build().unwrap()
}

#[test]
fn layer_groups_and_wyckoff_tables_match_pyxtal() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/layers.json")).unwrap();
    let groups = layer_groups().unwrap();
    assert_eq!(groups.len(), 80);
    let mut failures = Vec::new();
    let mut operation_aliases = 0;
    for case in &reference.cases {
        let Some(number) = case["number"].as_u64() else {
            continue;
        };
        let number = number as u32;
        let group = LayerGroup::from_number(number).unwrap();
        let expected_symbol = case["symbol"].as_str().unwrap();
        if normalize(&group.hm_symbol) != expected_symbol {
            failures.push(format!(
                "{number}: symbol {}, expected {expected_symbol}",
                group.hm_symbol
            ));
        }
        let expected_operations = case["operations"]
            .as_array()
            .unwrap()
            .iter()
            .map(fixture_operation)
            .collect::<Vec<_>>();
        let actual_operations = group
            .operations
            .iter()
            .map(|operation| operation_key(operation.rotation(), operation.translation()))
            .collect::<Vec<_>>();
        if case["operation_alias"].as_bool().unwrap_or(false) {
            operation_aliases += 1;
            if actual_operations.len() != expected_operations.len() {
                failures.push(format!("{number}: operation count differs"));
            }
        } else {
            let mut expected = expected_operations;
            let mut actual = actual_operations;
            expected.sort();
            actual.sort();
            if actual != expected {
                failures.push(format!("{number}: operation set differs"));
            }
        }
        let expected_wyckoffs = case["wyckoffs"].as_array().unwrap();
        let mut expected_wyckoffs = expected_wyckoffs
            .iter()
            .map(|position| {
                (
                    position["multiplicity"].as_u64().unwrap() as usize,
                    position["letter"].as_str().unwrap().to_owned(),
                )
            })
            .collect::<Vec<_>>();
        let mut actual_wyckoffs = LayerWyckoffPosition::list(group.hall_number)
            .unwrap()
            .into_iter()
            .map(|position| (position.multiplicity, position.letter.to_string()))
            .collect::<Vec<_>>();
        expected_wyckoffs.sort();
        actual_wyckoffs.sort();
        if actual_wyckoffs != expected_wyckoffs {
            failures.push(format!("{number}: Wyckoff labels differ"));
        }
        let structure = generated_layer(&group, case);
        let detected = detect_layer_symmetry(&structure, 1e-3)
            .unwrap_or_else(|error| panic!("{number}: layer detection: {error}"));
        if detected.number != number {
            failures.push(format!(
                "{number}: detected layer {}, expected {number}",
                detected.number
            ));
        }
    }
    let _ = record(Measurement::new(
        "layer_groups",
        "80 pyxtal groups",
        "L2",
        "pyxtal 1.1.5",
        "symbol/operation/wyckoff differences",
        failures.len() as f64,
        0.5,
    ));
    assert!(operation_aliases == 3);
    assert!(
        failures.is_empty(),
        "{} layer checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn graphene_hbn_and_mos2_layers_match_the_catalogue() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/layers.json")).unwrap();
    let structures = reference
        .cases
        .iter()
        .find(|case| case.get("structures").is_some())
        .expect("structure cases")["structures"]
        .as_array()
        .unwrap();
    assert_eq!(structures.len(), 3);
    let mut failures = Vec::new();
    for case in structures {
        let name = case["name"].as_str().unwrap();
        let text =
            std::fs::read_to_string(repository.join(case["file"].as_str().unwrap())).unwrap();
        let structure = read_cif(&text).unwrap();
        let detected = detect_layer_symmetry(&structure, 1e-3)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        let expected = case["number"].as_u64().unwrap() as u32;
        if detected.number != expected {
            failures.push(format!(
                "{name}: layer {}, expected {expected}",
                detected.number
            ));
        }
        if normalize(&detected.hm_symbol) != case["symbol"].as_str().unwrap() {
            failures.push(format!(
                "{name}: symbol {}, expected {}",
                detected.hm_symbol,
                case["symbol"].as_str().unwrap()
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{} layer structures differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn c60_is_icosahedral_against_the_build_coordinates() {
    let repository = root();
    let text =
        std::fs::read_to_string(repository.join("tests/materials/molecules/c60.xyz")).unwrap();
    let mut lines = text.lines();
    let count = lines.next().unwrap().trim().parse::<usize>().unwrap();
    lines.next();
    let mut points = Vec::with_capacity(count);
    for line in lines.take(count) {
        let mut parts = line.split_whitespace();
        let element = parts.next().unwrap().to_owned();
        let x = parts.next().unwrap().parse().unwrap();
        let y = parts.next().unwrap().parse().unwrap();
        let z = parts.next().unwrap().parse().unwrap();
        points.push((element, [x, y, z]));
    }
    let group = molecular_point_group(&points, 0.3).unwrap();
    assert_eq!(group.schoenflies, "Ih");
    assert_eq!(group.order, 120);
    assert_eq!(group.proper_rotations, 60);
    assert_eq!(group.improper_operations, 60);
    assert!(group.has_inversion);
    assert_eq!(group.mirrors, 15);
}

#[test]
fn symmetric_layer_operation_helper_is_stable() {
    let operation = SymOp::identity();
    assert_eq!(
        operation_key(operation.rotation(), operation.translation()),
        "1,0,0,0,1,0,0,0,1|0.000000,0.000000,0.000000"
    );
}
