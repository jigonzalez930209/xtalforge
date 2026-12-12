//! CIF read and P1 expansion against gemmi/pymatgen (Task 24.2.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn parse_formula(text: &str) -> BTreeMap<String, u64> {
    let mut counts = BTreeMap::new();
    let mut element = String::new();
    let mut number = String::new();
    for character in text.chars().chain(std::iter::once(' ')) {
        if character.is_ascii_uppercase() {
            if !element.is_empty() {
                counts.insert(std::mem::take(&mut element), number.parse().unwrap_or(1));
            }
            element = character.to_string();
            number.clear();
        } else if character.is_ascii_lowercase() {
            element.push(character);
        } else if character.is_ascii_digit() {
            number.push(character);
        } else if character == ' ' {
            if !element.is_empty() {
                counts.insert(std::mem::take(&mut element), number.parse().unwrap_or(1));
            }
            element.clear();
            number.clear();
        }
    }
    counts
}

#[test]
fn p1_expansion_matches_gemmi_and_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/read_p1.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let position_tolerance = reference.tolerance("position_A").unwrap();
    let density_tolerance = reference.tolerance("density_relative").unwrap();
    let mut failures = Vec::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let p1 = structure.p1().unwrap();
        let expected_atoms = case["atoms"].as_array().unwrap();
        let expected_density = case["density"].as_f64().unwrap();
        let expected_formula = case["formula"].as_str().unwrap();
        let expected_z = case["z"].as_u64().unwrap_or(0) as usize;
        let density_error =
            ((structure.density().unwrap() - expected_density) / expected_density).abs();
        let mut used = vec![false; expected_atoms.len()];
        let mut worst = 0.0_f64;
        for atom in &p1.atoms {
            let element = &atom.element;
            let mut best = None;
            for (index, expected) in expected_atoms.iter().enumerate() {
                if used[index] || expected["element"].as_str().unwrap() != element {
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
            match best {
                Some((index, distance)) if distance <= position_tolerance => {
                    used[index] = true;
                    worst = worst.max(distance);
                    let expected = &expected_atoms[index];
                    let occupancy = expected["occupancy"].as_f64().unwrap_or(1.0);
                    if (atom.occupancy - occupancy).abs() > 1e-6 {
                        failures.push(format!(
                            "{file}: atom {element} occupancy {} vs {occupancy}",
                            atom.occupancy
                        ));
                    }
                    let label = expected["label"].as_str().unwrap_or("");
                    if !label.is_empty() && atom.label != label {
                        failures.push(format!(
                            "{file}: atom {element} label {:?} vs {label:?}",
                            atom.label
                        ));
                    }
                }
                other => {
                    failures.push(format!("{file}: atom {element} mismatch {other:?}"));
                }
            }
        }
        let actual_formula: BTreeMap<String, u64> = structure
            .cell_contents()
            .iter()
            .map(|(element, count)| (element.clone(), count.round() as u64))
            .collect();
        let formula_match = actual_formula == parse_formula(expected_formula);
        let z_match = expected_z == 0 || p1.n_atoms() / expected_z.max(1) > 0;
        let _ = record(Measurement::new(
            "read_cif",
            file,
            "L2",
            "gemmi 0.7.5",
            "max_position_A",
            worst,
            position_tolerance,
        ));
        let _ = record(Measurement::new(
            "read_cif",
            file,
            "L2",
            "pymatgen 2026.10.24",
            "density_relative",
            density_error,
            density_tolerance,
        ));
        if density_error > density_tolerance
            || !formula_match
            || !z_match
            || !used.iter().all(|value| *value)
        {
            failures.push(format!(
                "{file}: density {density_error:.3e} formula {formula_match} used {}/{}",
                used.iter().filter(|value| **value).count(),
                expected_atoms.len()
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{} read/P1 differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
