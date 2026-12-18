//! Periodic neighbor search against ASE (Task 24.2.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::{BTreeMap, BTreeSet};
use std::path::{Path, PathBuf};
use xtalforge_core::neighbors;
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
fn neighbor_pairs_match_ase_and_matscipy_at_three_cutoffs() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/neighbors.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let distance_tolerance = reference.tolerance("distance_A").unwrap();
    let position_tolerance = reference.tolerance("position_A").unwrap();
    assert_eq!(reference.cases.len(), 8);
    let mut failures = Vec::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let p1 = structure.p1().unwrap();
        let reference_atoms = case["atoms"].as_array().unwrap();
        assert_eq!(reference_atoms.len(), p1.n_atoms(), "{file}: atom count");
        let mut mapping = Vec::with_capacity(reference_atoms.len());
        for reference_atom in reference_atoms {
            let element = reference_atom["element"].as_str().unwrap();
            let frac = [
                reference_atom["frac"][0].as_f64().unwrap(),
                reference_atom["frac"][1].as_f64().unwrap(),
                reference_atom["frac"][2].as_f64().unwrap(),
            ];
            let mut best = None;
            for (index, atom) in p1.atoms.iter().enumerate() {
                if atom.element != element {
                    continue;
                }
                let distance = p1.lattice.distance(atom.frac, frac);
                if best.is_none_or(|(_, current): (usize, f64)| distance < current) {
                    best = Some((index, distance));
                }
            }
            let (index, distance) = best.unwrap_or_else(|| panic!("{file}: no atom for {element}"));
            assert!(
                distance <= position_tolerance,
                "{file}: atom mapping {distance}"
            );
            mapping.push(index);
        }
        for cutoff in case["cutoffs"].as_array().unwrap() {
            let value = cutoff["cutoff"].as_f64().unwrap();
            let expected = cutoff["pairs"].as_array().unwrap();
            let actual = neighbors(&structure, value).unwrap();
            let mut actual_map = BTreeMap::new();
            let mut actual_keys = BTreeSet::new();
            for neighbor in &actual {
                let (first, second, image) = canonical_pair(neighbor.i, neighbor.j, neighbor.image);
                actual_map.insert((first, second, image), neighbor.distance);
                actual_keys.insert((first, second, image));
            }
            let mut expected_map = BTreeMap::new();
            for pair in expected {
                let i = mapping[pair["i"].as_u64().unwrap() as usize];
                let j = mapping[pair["j"].as_u64().unwrap() as usize];
                let mut image = [
                    pair["image"][0].as_i64().unwrap() as i32,
                    pair["image"][1].as_i64().unwrap() as i32,
                    pair["image"][2].as_i64().unwrap() as i32,
                ];
                let (first, second) = if i <= j { (i, j) } else { (j, i) };
                if i > j {
                    image = [-image[0], -image[1], -image[2]];
                }
                expected_map.insert((first, second, image), pair["distance"].as_f64().unwrap());
            }
            let mut missing = 0;
            let mut worst = 0.0_f64;
            for (key, expected_distance) in &expected_map {
                if let Some(distance) = actual_map.remove(key) {
                    worst = worst.max((distance - expected_distance).abs());
                } else {
                    missing += 1;
                }
            }
            let extra = actual_map.len();
            let passed = missing == 0 && extra == 0 && worst <= distance_tolerance;
            let _ = record(Measurement::new(
                "neighbors",
                format!("{file}@{value}"),
                "L2",
                "ASE 3.29.0",
                "pair_set_differences",
                (missing + extra) as f64,
                0.5,
            ));
            let _ = record(Measurement::new(
                "neighbors",
                format!("{file}@{value}"),
                "L2",
                "ASE 3.29.0",
                "max_distance_A",
                worst,
                distance_tolerance,
            ));
            if !passed {
                failures.push(format!(
                    "{file}@{value}: {missing} missing, {extra} extra, worst distance {worst:.3e}"
                ));
            }
            let mut matscipy_keys = BTreeSet::new();
            for pair in cutoff["matscipy"].as_array().unwrap() {
                let i = mapping[pair["i"].as_u64().unwrap() as usize];
                let j = mapping[pair["j"].as_u64().unwrap() as usize];
                let image = [
                    pair["image"][0].as_i64().unwrap() as i32,
                    pair["image"][1].as_i64().unwrap() as i32,
                    pair["image"][2].as_i64().unwrap() as i32,
                ];
                matscipy_keys.insert(canonical_pair(i, j, image));
            }
            let differences = actual_keys.symmetric_difference(&matscipy_keys).count();
            let _ = record(Measurement::new(
                "neighbors",
                format!("{file}@{value}"),
                "L2",
                "matscipy 1.3.1",
                "pair_set_differences",
                differences as f64,
                0.0,
            ));
            if differences != 0 {
                failures.push(format!(
                    "{file}@{value}: {differences} pairs differ from matscipy"
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} neighbor sets differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

fn canonical_pair(i: usize, j: usize, image: [i32; 3]) -> (usize, usize, [i32; 3]) {
    if i <= j {
        (i, j, image)
    } else {
        (j, i, [-image[0], -image[1], -image[2]])
    }
}
