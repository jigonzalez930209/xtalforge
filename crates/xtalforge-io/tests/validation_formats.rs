//! Cross-tool format validation against ASE, pymatgen, gemmi, RDKit and
//! Open Babel (Task 24.2.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::Structure;
use xtalforge_io::{read_structure, write_structure};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn matrix(value: &serde_json::Value) -> [[f64; 3]; 3] {
    let rows = value.as_array().unwrap();
    std::array::from_fn(|row| std::array::from_fn(|axis| rows[row][axis].as_f64().unwrap()))
}

fn lattice_error(actual: &Structure, expected: &[[f64; 3]; 3]) -> f64 {
    actual
        .lattice()
        .matrix()
        .iter()
        .flatten()
        .zip(expected.iter().flatten())
        .map(|(left, right)| (left - right).abs())
        .fold(0.0_f64, f64::max)
}

fn periodic_position_error(
    actual: &Structure,
    expected_atoms: &[serde_json::Value],
) -> Result<f64, String> {
    let p1 = actual.p1().map_err(|error| error.to_string())?;
    if p1.atoms.len() != expected_atoms.len() {
        return Err(format!(
            "{} atoms vs {} expected",
            p1.atoms.len(),
            expected_atoms.len()
        ));
    }
    let mut used = vec![false; expected_atoms.len()];
    let mut worst = 0.0_f64;
    for atom in &p1.atoms {
        let mut best = None;
        for (index, expected) in expected_atoms.iter().enumerate() {
            if used[index] || expected["element"].as_str().unwrap() != atom.element {
                continue;
            }
            let frac = [
                expected["frac"][0].as_f64().unwrap(),
                expected["frac"][1].as_f64().unwrap(),
                expected["frac"][2].as_f64().unwrap(),
            ];
            let distance = p1.lattice.distance(atom.frac, frac);
            if best.is_none_or(|(_, current): (usize, f64)| distance < current) {
                best = Some((index, distance));
            }
        }
        let Some((index, distance)) = best else {
            return Err(format!("no expected {} atom left", atom.element));
        };
        used[index] = true;
        worst = worst.max(distance);
    }
    if used.iter().any(|value| !*value) {
        return Err("expected atoms were not all matched".to_owned());
    }
    Ok(worst)
}

fn molecule_position_error(
    actual: &Structure,
    expected_atoms: &[serde_json::Value],
) -> Result<f64, String> {
    let p1 = actual.p1().map_err(|error| error.to_string())?;
    if p1.atoms.len() != expected_atoms.len() {
        return Err(format!(
            "{} atoms vs {} expected",
            p1.atoms.len(),
            expected_atoms.len()
        ));
    }
    let mut actual_cart = Vec::with_capacity(p1.atoms.len());
    for (index, atom) in p1.atoms.iter().enumerate() {
        let expected_element = expected_atoms[index]["element"].as_str().unwrap();
        if atom.element != expected_element {
            return Err(format!(
                "atom {index}: element {} vs {expected_element}",
                atom.element
            ));
        }
        actual_cart.push(p1.lattice.to_cart(atom.frac));
    }
    let origin = actual_cart[0];
    let mut worst = 0.0_f64;
    for (index, expected) in expected_atoms.iter().enumerate() {
        let expected_point = [
            expected["cart"][0].as_f64().unwrap(),
            expected["cart"][1].as_f64().unwrap(),
            expected["cart"][2].as_f64().unwrap(),
        ];
        let expected_base = [
            expected_atoms[0]["cart"][0].as_f64().unwrap(),
            expected_atoms[0]["cart"][1].as_f64().unwrap(),
            expected_atoms[0]["cart"][2].as_f64().unwrap(),
        ];
        let actual_relative = [
            actual_cart[index][0] - origin[0],
            actual_cart[index][1] - origin[1],
            actual_cart[index][2] - origin[2],
        ];
        let expected_relative = [
            expected_point[0] - expected_base[0],
            expected_point[1] - expected_base[1],
            expected_point[2] - expected_base[2],
        ];
        for axis in 0..3 {
            worst = worst.max((actual_relative[axis] - expected_relative[axis]).abs());
        }
    }
    Ok(worst)
}

fn check_structure_case(reference: &ReferenceFile, case: &serde_json::Value) -> f64 {
    let name = case["name"].as_str().unwrap();
    let format = case["format"].as_str().unwrap();
    let tool = case["tool"].as_str().unwrap();
    let content = case["content"].as_str().unwrap();
    let tolerance = reference
        .tolerance(case["tolerance_key"].as_str().unwrap())
        .unwrap();
    let structure =
        read_structure(content, format).unwrap_or_else(|error| panic!("{name}: {error}"));
    let position_error = if case["periodic"].as_bool().unwrap() {
        let lattice_key = reference.tolerance("lattice_A").unwrap();
        let lattice_error = lattice_error(&structure, &matrix(&case["lattice"]));
        assert!(
            lattice_error <= lattice_key,
            "{name}: lattice error {lattice_error:.3e}"
        );
        periodic_position_error(&structure, case["atoms"].as_array().unwrap()).unwrap()
    } else {
        molecule_position_error(&structure, case["atoms"].as_array().unwrap()).unwrap()
    };
    let reference_label = match tool {
        "ase" => "ASE 3.29.0",
        "pymatgen" => "pymatgen 2026.10.24",
        "gemmi" => "gemmi 0.7.5",
        "rdkit" => "RDKit 2026.9.3",
        "openbabel" => "Open Babel 3.1.1",
        other => other,
    };
    let _ = record(Measurement::new(
        "interop_formats",
        name,
        "L2",
        reference_label,
        "max_position_A",
        position_error,
        tolerance,
    ));
    assert!(
        position_error <= tolerance,
        "{name}: position error {position_error:.3e} > {tolerance:.3e}"
    );
    if let Some(props) = case.get("props") {
        let sites = structure.sites();
        for (index, forces) in props["forces"].as_array().unwrap().iter().enumerate() {
            let expected: Vec<f64> = forces
                .as_array()
                .unwrap()
                .iter()
                .map(|value| value.as_f64().unwrap())
                .collect();
            let actual = sites[index]
                .props()
                .get("forces")
                .and_then(serde_json::Value::as_array)
                .unwrap();
            for axis in 0..3 {
                assert!(
                    (actual[axis].as_f64().unwrap() - expected[axis]).abs() <= 1e-6,
                    "{name}: force column {index}/{axis}"
                );
            }
            let charge = props["charge"][index].as_f64().unwrap();
            let actual_charge = sites[index]
                .props()
                .get("charge")
                .and_then(serde_json::Value::as_f64)
                .unwrap();
            assert!(
                (actual_charge - charge).abs() <= 1e-6,
                "{name}: charge column {index}"
            );
        }
        for (key, expected) in case["metadata"].as_object().unwrap() {
            assert_eq!(
                structure
                    .metadata()
                    .get(key)
                    .and_then(serde_json::Value::as_str),
                expected.as_str(),
                "{name}: metadata {key}"
            );
        }
    }
    if let Some(expected_bonds) = case.get("bonds") {
        let mut actual: Vec<(usize, usize, f64)> = structure
            .explicit_bonds()
            .iter()
            .filter(|bond| !bond.remove)
            .map(|bond| {
                let (i, j) = if bond.i <= bond.j {
                    (bond.i, bond.j)
                } else {
                    (bond.j, bond.i)
                };
                (i, j, bond.order)
            })
            .collect();
        actual.sort_by_key(|left| (left.0, left.1));
        let expected: Vec<(usize, usize, f64)> = expected_bonds
            .as_array()
            .unwrap()
            .iter()
            .map(|bond| {
                (
                    bond[0].as_u64().unwrap() as usize,
                    bond[1].as_u64().unwrap() as usize,
                    bond[2].as_f64().unwrap(),
                )
            })
            .collect();
        assert_eq!(actual.len(), expected.len(), "{name}: bond count");
        for (left, right) in actual.iter().zip(&expected) {
            assert_eq!((left.0, left.1), (right.0, right.1), "{name}: bond pair");
            assert!((left.2 - right.2).abs() <= 1e-9, "{name}: bond order");
        }
    }
    position_error
}

#[test]
fn reference_structure_formats_match_the_reference_tools() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/formats.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let mut structure_cases = 0usize;
    for case in &reference.cases {
        if case["kind"].as_str().unwrap() == "structure" {
            let _ = check_structure_case(&reference, case);
            structure_cases += 1;
        }
    }
    assert!(structure_cases >= 16);
}

#[test]
fn every_writable_structure_format_round_trips_through_xtalforge() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/formats.json")).unwrap();
    let mut checked = Vec::new();
    for case in &reference.cases {
        if case["kind"] != "structure" || case["format"] == "mmcif" {
            continue;
        }
        let name = case["name"].as_str().unwrap();
        let format = case["format"].as_str().unwrap();
        let structure = read_structure(case["content"].as_str().unwrap(), format).unwrap();
        let written =
            write_structure(&structure, format).unwrap_or_else(|error| panic!("{name}: {error}"));
        let back = read_structure(&written, format).unwrap();
        let tolerance = reference
            .tolerance(case["tolerance_key"].as_str().unwrap())
            .unwrap();
        let position_error = if case["periodic"].as_bool().unwrap() {
            let lattice_key = reference.tolerance("lattice_A").unwrap();
            let lattice_error = lattice_error(&back, &matrix(&case["lattice"]));
            assert!(lattice_error <= lattice_key, "{name}: round-trip lattice");
            periodic_position_error(&back, case["atoms"].as_array().unwrap()).unwrap()
        } else {
            molecule_position_error(&back, case["atoms"].as_array().unwrap()).unwrap()
        };
        assert!(
            position_error <= tolerance,
            "{name}: round-trip position {position_error:.3e}"
        );
        let _ = record(Measurement::new(
            "write",
            format,
            "L2",
            "xtalforge round trip",
            "max_position_A",
            position_error,
            tolerance,
        ));
        checked.push(format.to_owned());
    }
    for expected in [
        "cif",
        "poscar",
        "pmg-json",
        "cssr",
        "gen",
        "lammps-data",
        "shelx",
        "pdb",
        "xyz",
        "extxyz",
        "sdf",
    ] {
        assert!(
            checked.iter().any(|format| format == expected),
            "missing {expected}"
        );
    }
}
