//! Random crystal generators against spglib and PyXtal (Task 24.11.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use serde_json::Value;
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder, neighbors};
use xtalforge_generation::{
    CrystalOptions, LayerCrystalOptions, MolecularCrystalOptions, RodCrystalOptions,
    generate_crystal, generate_layer_crystal, generate_molecular_crystal, generate_rod_crystal,
    rod_groups,
};
use xtalforge_symmetry::{SymmetryOptions, detect_layer_symmetry, detect_symmetry};
use xtalforge_testkit::ReferenceFile;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn composition(value: &Value) -> Vec<(String, u32)> {
    let mut items: Vec<(String, u32)> = value
        .as_object()
        .unwrap()
        .iter()
        .map(|(element, count)| (element.clone(), count.as_u64().unwrap() as u32))
        .collect();
    items.sort_by(|first, second| first.0.cmp(&second.0));
    items
}

fn mult_map(value: &Value) -> BTreeMap<String, u32> {
    value
        .as_object()
        .unwrap()
        .iter()
        .map(|(letter, count)| (letter.clone(), count.as_u64().unwrap() as u32))
        .collect()
}

fn letters(value: &Value) -> Vec<String> {
    value
        .as_array()
        .unwrap()
        .iter()
        .map(|letter| letter.as_str().unwrap().to_owned())
        .collect()
}

fn per_site_counts(structure: &Structure, sites: usize) -> Result<Vec<usize>, String> {
    let p1 = structure.p1().map_err(|error| error.message())?;
    let mut counts = vec![0usize; sites];
    for atom in &p1.atoms {
        let Some(count) = counts.get_mut(atom.site_idx) else {
            return Err(format!("P1 atom references missing site {}", atom.site_idx));
        };
        *count += 1;
    }
    Ok(counts)
}

fn minimum_distance_ok(structure: &Structure, minimum: f64) -> Result<bool, String> {
    let p1 = structure.as_p1().map_err(|error| error.message())?;
    let pairs = neighbors(&p1, minimum).map_err(|error| error.message())?;
    Ok(pairs
        .iter()
        .filter(|pair| pair.distance > 1e-6)
        .all(|pair| pair.distance >= minimum - 1e-4))
}

fn check_rod_operations(structure: &Structure, group_number: u32) -> Result<(), String> {
    let groups = rod_groups().map_err(|error| error.message())?;
    let group = groups
        .iter()
        .find(|group| group.number == group_number)
        .ok_or_else(|| format!("missing rod group {group_number}"))?;
    let p1 = structure.p1().map_err(|error| error.message())?;
    for operation in &group.operations {
        for atom in &p1.atoms {
            let image = operation.apply(atom.frac);
            let matched = p1.atoms.iter().any(|other| {
                other.element == atom.element && p1.lattice.distance(image, other.frac) < 1e-3
            });
            if !matched {
                return Err(format!(
                    "rod group {group_number} operation does not preserve atom {}",
                    atom.label
                ));
            }
        }
    }
    Ok(())
}

fn water() -> Structure {
    let lattice = Lattice::from_parameters(10.0, 10.0, 10.0, 90.0, 90.0, 90.0).expect("lattice");
    StructureBuilder::new("water", lattice)
        .site(Site::new("O1", "O", [0.5, 0.5, 0.5]).expect("O"))
        .site(Site::new("H2", "H", [0.596, 0.5, 0.5]).expect("H"))
        .site(Site::new("H3", "H", [0.476, 0.593, 0.5]).expect("H"))
        .build()
        .expect("water")
}

fn angle_degrees(first: [f64; 3], second: [f64; 3]) -> f64 {
    let dot = first[0] * second[0] + first[1] * second[1] + first[2] * second[2];
    let one = (first[0] * first[0] + first[1] * first[1] + first[2] * first[2]).sqrt();
    let two = (second[0] * second[0] + second[1] * second[1] + second[2] * second[2]).sqrt();
    (dot / (one * two)).clamp(-1.0, 1.0).acos().to_degrees()
}

fn check_water_crystal(
    structure: &Structure,
    molecules: usize,
    minimum: f64,
) -> Result<f64, String> {
    let p1 = structure.p1().map_err(|error| error.message())?;
    let oxygens: Vec<_> = p1.atoms.iter().filter(|atom| atom.element == "O").collect();
    if oxygens.len() != molecules {
        return Err(format!(
            "expected {molecules} oxygen atoms, got {}",
            oxygens.len()
        ));
    }
    let mut groups: Vec<Vec<usize>> = (0..oxygens.len()).map(|index| vec![index]).collect();
    for (index, atom) in p1.atoms.iter().enumerate() {
        if atom.element != "H" {
            continue;
        }
        let nearest = oxygens
            .iter()
            .enumerate()
            .min_by(|(_, left), (_, right)| {
                p1.lattice
                    .distance(atom.frac, left.frac)
                    .total_cmp(&p1.lattice.distance(atom.frac, right.frac))
            })
            .map(|(index, _)| index)
            .ok_or_else(|| "no oxygen atom".to_owned())?;
        groups[nearest].push(index);
    }
    let mut minimum_distance = f64::INFINITY;
    for group in &groups {
        if group.len() != 3 {
            return Err(format!("water molecule has {} atoms", group.len()));
        }
        let center = p1.atoms[group[0]].frac;
        let mut vectors = Vec::new();
        for &index in &group[1..] {
            let point = p1.atoms[index].frac;
            let delta = [
                point[0] - center[0],
                point[1] - center[1],
                point[2] - center[2],
            ];
            let (image, distance) = p1.lattice.minimum_image(delta);
            if (distance - 0.96).abs() > 1e-3 {
                return Err(format!("water O-H distance is {distance}"));
            }
            vectors.push(p1.lattice.to_cart(image));
        }
        let angle = angle_degrees(vectors[0], vectors[1]);
        if (angle - 104.47).abs() > 0.1 {
            return Err(format!("water H-O-H angle is {angle}"));
        }
    }
    for first in 0..groups.len() {
        for second in first + 1..groups.len() {
            for &left in &groups[first] {
                for &right in &groups[second] {
                    let distance = p1
                        .lattice
                        .distance(p1.atoms[left].frac, p1.atoms[right].frac);
                    if distance < minimum_distance {
                        minimum_distance = distance;
                    }
                }
            }
        }
    }
    if minimum_distance < minimum - 1e-4 {
        return Err(format!(
            "intermolecular distance {minimum_distance} below {minimum}"
        ));
    }
    Ok(minimum_distance)
}

fn replay_case(kind: &str, number: u32, mult: &BTreeMap<String, u32>, case: &Value, symprec: f64) {
    if kind == "molecule-crystal" {
        let options = MolecularCrystalOptions {
            space_group: number,
            molecule: water(),
            copies: case["copies"].as_u64().expect("copies") as u32,
            volume_per_atom: case["volume_per_atom"].as_f64().expect("volume"),
            min_distance: case["min_distance"].as_f64().expect("min_distance"),
            tolerance: 0.25,
            max_attempts: case["max_attempts"].as_u64().expect("attempts") as usize,
            seed: case["seed"].as_u64().expect("seed"),
        };
        let crystal = generate_molecular_crystal(&options).expect("molecule crystal");
        assert_eq!(crystal.space_group, number);
        assert_eq!(
            crystal.wyckoffs,
            letters(&case["wyckoffs"]),
            "molecule {number}: wyckoffs"
        );
        assert_eq!(
            crystal.molecules_per_cell,
            case["molecules_per_cell"].as_u64().unwrap() as usize
        );
        assert_eq!(crystal.attempt, case["attempt"].as_u64().unwrap() as usize);
        let minimum = check_water_crystal(
            &crystal.structure,
            crystal.molecules_per_cell,
            options.min_distance,
        )
        .expect("water crystal geometry");
        if let Some(recorded) = case["minimum_intermolecular_distance"].as_f64() {
            assert!(
                (minimum - recorded).abs() < 1e-3,
                "molecule {number}: {minimum} vs {recorded}"
            );
        } else {
            assert_eq!(crystal.molecules_per_cell, 1);
        }
        return;
    }
    let options_composition = composition(&case["composition"]);
    let total: u32 = options_composition.iter().map(|(_, count)| *count).sum();
    let seed = case["seed"].as_u64().expect("seed");
    let max_attempts = case["max_attempts"].as_u64().expect("attempts") as usize;
    let minimum = 1.0;
    let (structure, result_letters, attempt) = match kind {
        "space-group" => {
            let crystal = generate_crystal(&CrystalOptions {
                space_group: number,
                composition: options_composition,
                volume_per_atom: 20.0,
                min_distance: minimum,
                max_attempts,
                seed,
            })
            .expect("crystal");
            assert_eq!(crystal.space_group, number);
            (crystal.structure, crystal.wyckoffs, crystal.attempt)
        }
        "layer-group" => {
            let crystal = generate_layer_crystal(&LayerCrystalOptions {
                layer_group: number,
                composition: options_composition,
                area_per_atom: 10.0,
                min_distance: minimum,
                max_attempts,
                seed,
            })
            .expect("layer");
            assert_eq!(crystal.layer_group, number);
            (crystal.structure, crystal.wyckoffs, crystal.attempt)
        }
        "rod-group" => {
            let crystal = generate_rod_crystal(&RodCrystalOptions {
                rod_group: number,
                composition: options_composition,
                repeat: 8.0,
                min_distance: minimum,
                max_attempts,
                seed,
            })
            .expect("rod");
            assert_eq!(crystal.layer_group, number);
            (crystal.structure, crystal.wyckoffs, crystal.attempt)
        }
        other => panic!("unknown kind {other}"),
    };
    let expected_letters = letters(&case["wyckoffs"]);
    assert_eq!(result_letters, expected_letters, "{kind} {number}: letters");
    assert_eq!(attempt as u64, case["attempt"].as_u64().unwrap());
    let counts = per_site_counts(&structure, expected_letters.len()).expect("counts");
    let mut expected_counts = Vec::new();
    for letter in &expected_letters {
        expected_counts.push(*mult.get(letter).expect("letter multiplicity") as usize);
    }
    assert_eq!(counts, expected_counts, "{kind} {number}: multiplicities");
    assert_eq!(counts.iter().sum::<usize>(), total as usize);
    assert!(
        minimum_distance_ok(&structure, minimum).expect("distance check"),
        "{kind} {number}: minimum distance"
    );
    match kind {
        "space-group" => {
            let dataset = detect_symmetry(
                &structure,
                SymmetryOptions {
                    symprec,
                    ..SymmetryOptions::default()
                },
            )
            .expect("space group");
            assert_eq!(dataset.number, number);
        }
        "layer-group" => {
            let dataset = detect_layer_symmetry(&structure, symprec).expect("layer group");
            assert_eq!(dataset.number, number);
        }
        "rod-group" => {
            let groups = rod_groups().expect("rod catalogue");
            let group_entry = groups
                .iter()
                .find(|entry| entry.number == number)
                .expect("rod group");
            assert_eq!(
                group_entry.operations.len() as u64,
                case["operation_count"].as_u64().unwrap()
            );
            check_rod_operations(&structure, number).expect("rod operations");
        }
        _ => {}
    }
}

fn check_fixture_metadata(reference: &ReferenceFile) -> BTreeMap<String, usize> {
    let mut counts = BTreeMap::<String, usize>::new();
    let mut cases_checked = 0usize;
    for group in &reference.cases {
        let kind = group["kind"].as_str().expect("kind");
        let number = group["number"].as_u64().expect("number") as u32;
        counts
            .entry(kind.to_owned())
            .and_modify(|count| *count += 1)
            .or_insert(1);
        let mult = mult_map(&group["wyckoff_multiplicities"]);
        let group_cases = group["cases"].as_array().expect("cases");
        assert!(!group_cases.is_empty());
        for case in group_cases {
            cases_checked += 1;
            if kind == "molecule-crystal" {
                assert_eq!(case["copies"], 1);
                let case_letters = letters(&case["wyckoffs"]);
                assert_eq!(case_letters.len(), 1);
                assert_eq!(
                    *mult.get(&case_letters[0]).expect("letter multiplicity") as u64,
                    case["molecules_per_cell"].as_u64().unwrap()
                );
                assert_eq!(case["spglib_group"], number);
                if let Some(recorded) = case["minimum_intermolecular_distance"].as_f64() {
                    assert!(recorded >= case["min_distance"].as_f64().unwrap() - 1e-4);
                }
            } else {
                let expected_letters = letters(&case["wyckoffs"]);
                let orbit_counts: Vec<usize> = case["orbit_multiplicities"]
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|value| value.as_u64().unwrap() as usize)
                    .collect();
                assert_eq!(expected_letters.len(), orbit_counts.len());
                for (letter, count) in expected_letters.iter().zip(&orbit_counts) {
                    assert_eq!(
                        *mult.get(letter).expect("letter multiplicity") as usize,
                        *count,
                        "{kind} {number}: fixture multiplicity for {letter}"
                    );
                }
                let total: usize = composition(&case["composition"])
                    .iter()
                    .map(|(_, count)| *count as usize)
                    .sum();
                assert_eq!(orbit_counts.iter().sum::<usize>(), total);
                if kind == "space-group" || kind == "layer-group" {
                    assert_eq!(case["spglib_group"].as_u64().unwrap() as u32, number);
                } else {
                    assert_eq!(case["pyxtal_operations_preserve"], Value::Bool(true));
                }
                let statistics = &case["statistics"];
                for (tool, key) in [("xtalforge", "mean_attempt"), ("pyxtal", "mean_attempts")] {
                    let successes = statistics[tool]["successes"].as_u64().unwrap();
                    let mean = statistics[tool][key].as_f64().unwrap();
                    assert!(successes <= 3, "{tool}: successes {successes}");
                    assert!(mean.is_finite(), "{tool}: mean attempts");
                    assert_eq!(successes == 0, mean == 0.0, "{tool}: mean/success");
                }
            }
        }
    }
    assert_eq!(counts["space-group"], 230);
    assert_eq!(counts["layer-group"], 80);
    assert_eq!(counts["rod-group"], 75);
    assert_eq!(counts["molecule-crystal"], 11);
    assert_eq!(cases_checked, 230 * 2 + 80 * 2 + 75 * 2 + 11);
    counts
}

#[test]
fn random_crystal_fixture_is_complete_and_replays_representatives() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/random_crystals.json"))
            .expect("fixture");
    reference.verify_inputs(&repository).expect("input digests");
    let symprec = reference.tolerance("symprec_angstrom").expect("symprec");
    assert_eq!(reference.cases.len(), 396);
    check_fixture_metadata(&reference);
    let selections: [(&str, &[u32]); 4] = [
        ("space-group", &[1, 2, 14, 62, 88, 129, 166, 194, 225]),
        ("layer-group", &[1, 2, 10, 40, 60, 80]),
        ("rod-group", &[1, 2, 3, 14, 42, 75]),
        ("molecule-crystal", &[1, 2, 9, 14, 35, 62, 129]),
    ];
    let mut replayed = 0usize;
    for group in &reference.cases {
        let kind = group["kind"].as_str().expect("kind");
        let number = group["number"].as_u64().expect("number") as u32;
        let Some((_, numbers)) = selections.iter().find(|(name, _)| *name == kind) else {
            continue;
        };
        if !numbers.contains(&number) {
            continue;
        }
        let mult = mult_map(&group["wyckoff_multiplicities"]);
        let cases = group["cases"].as_array().expect("cases");
        let case = if kind == "molecule-crystal" {
            &cases[0]
        } else {
            cases
                .iter()
                .min_by_key(|case| {
                    let total: u64 = case["composition"]
                        .as_object()
                        .unwrap()
                        .values()
                        .map(|value| value.as_u64().unwrap_or(u64::MAX))
                        .sum();
                    (total, case["attempt"].as_u64().unwrap_or(u64::MAX))
                })
                .expect("case")
        };
        replay_case(kind, number, &mult, case, symprec);
        replayed += 1;
    }
    assert_eq!(replayed, 28);
}

#[test]
#[ignore = "slow full replay of all 396 random-crystal groups; run with --ignored"]
fn random_crystal_full_campaign_replays() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/random_crystals.json"))
            .expect("fixture");
    reference.verify_inputs(&repository).expect("input digests");
    let symprec = reference.tolerance("symprec_angstrom").expect("symprec");
    check_fixture_metadata(&reference);
    for group in &reference.cases {
        let kind = group["kind"].as_str().expect("kind");
        let number = group["number"].as_u64().expect("number") as u32;
        let mult = mult_map(&group["wyckoff_multiplicities"]);
        let cases = group["cases"].as_array().expect("cases");
        let case = if kind == "molecule-crystal" {
            &cases[0]
        } else {
            cases
                .iter()
                .min_by_key(|case| {
                    let total: u64 = case["composition"]
                        .as_object()
                        .unwrap()
                        .values()
                        .map(|value| value.as_u64().unwrap_or(u64::MAX))
                        .sum();
                    (total, case["attempt"].as_u64().unwrap_or(u64::MAX))
                })
                .expect("case")
        };
        replay_case(kind, number, &mult, case, symprec);
    }
}
