//! Derivative structures, disorder and ordering ranking (Task 24.6.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_analysis::{
    DerivativeMode, DerivativeOptions, OrderingOptions, derivative_structures,
    disorder_composition, disorder_density, disorder_groups, orderings,
};
use xtalforge_io::read_cif;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn determinant(matrix: [[i32; 3]; 3]) -> i64 {
    let [[a, b, c], [d, e, f], [g, h, i]] = matrix;
    i64::from(a) * (i64::from(e) * i64::from(i) - i64::from(f) * i64::from(h))
        - i64::from(b) * (i64::from(d) * i64::from(i) - i64::from(f) * i64::from(g))
        + i64::from(c) * (i64::from(d) * i64::from(h) - i64::from(e) * i64::from(g))
}

#[test]
fn enumlib_and_published_counts_match_derivative_structures() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/derivatives_enumlib.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let exact = reference.tolerance("count_exact").unwrap();
    let occupancy_tolerance = reference.tolerance("occupancy_absolute").unwrap();
    let composition_tolerance = reference.tolerance("composition_absolute").unwrap();
    let density_tolerance = reference.tolerance("density_relative").unwrap();
    let mut count_mismatches = 0usize;
    let mut worst_occupancy = 0.0_f64;
    let mut worst_composition = 0.0_f64;
    let mut worst_density = 0.0_f64;
    let mut compared = 0usize;
    for case in &reference.cases {
        let Some(name) = case.get("name").and_then(serde_json::Value::as_str) else {
            continue;
        };
        let Some(file) = case.get("file").and_then(serde_json::Value::as_str) else {
            continue;
        };
        if name == "ewald-orderings" {
            continue;
        }
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let max_index = case["max_index"].as_u64().unwrap() as u32;
        let part = derivative_structures(
            &structure,
            &DerivativeOptions {
                min_index: 1,
                max_index,
                max_structures: 100_000,
                max_candidates: 5_000_000,
                mode: DerivativeMode::Part,
                ..DerivativeOptions::default()
            },
        )
        .unwrap();
        let mut actual: BTreeMap<u32, usize> = BTreeMap::new();
        for derivative in &part {
            let index = u32::try_from(determinant(derivative.matrix).unsigned_abs()).unwrap();
            *actual.entry(index).or_default() += 1;
            let expected_sites =
                case["disorder"]["n_sites"].as_u64().unwrap() as usize * index as usize;
            assert_eq!(
                derivative.decoration.len(),
                expected_sites,
                "{name} index {index} decoration length"
            );
            assert_eq!(
                derivative.supercell.sites().len(),
                expected_sites,
                "{name} index {index} supercell size"
            );
            assert!(derivative.symmetry_count >= 1);
        }
        let expected_part = case["part_counts"].as_object().unwrap();
        for (index, count) in expected_part {
            let index_number: u32 = index.parse().unwrap();
            let expected = count.as_u64().unwrap() as usize;
            let found = actual.get(&index_number).copied().unwrap_or(0);
            if found != expected {
                count_mismatches += 1;
            }
            assert_eq!(found, expected, "{name}: part index {index}");
        }
        let published = case["published_part_counts"].as_object().unwrap();
        for (index, count) in published {
            let expected = count.as_u64().unwrap() as usize;
            assert_eq!(
                actual
                    .get(&index.parse::<u32>().unwrap())
                    .copied()
                    .unwrap_or(0),
                expected,
                "{name}: published Hart-Forcade index {index}"
            );
        }
        let occupancy = derivative_structures(
            &structure,
            &DerivativeOptions {
                min_index: 1,
                max_index,
                max_structures: 100_000,
                max_candidates: 5_000_000,
                mode: DerivativeMode::Occupancy,
                ..DerivativeOptions::default()
            },
        )
        .unwrap();
        let mut occupancy_counts: BTreeMap<u32, usize> = BTreeMap::new();
        for derivative in &occupancy {
            let index = u32::try_from(determinant(derivative.matrix).unsigned_abs()).unwrap();
            *occupancy_counts.entry(index).or_default() += 1;
        }
        for (index, count) in case["occupancy_counts"].as_object().unwrap() {
            let index_number: u32 = index.parse().unwrap();
            let expected = count.as_u64().unwrap() as usize;
            let found = occupancy_counts.get(&index_number).copied().unwrap_or(0);
            if found != expected {
                count_mismatches += 1;
            }
            assert_eq!(found, expected, "{name}: occupancy index {index}");
        }
        let groups = disorder_groups(&structure).unwrap();
        let expected_sites = case["disorder"]["sites"].as_array().unwrap();
        assert_eq!(
            groups.len(),
            expected_sites.len(),
            "{name}: disorder groups"
        );
        for expected_site in expected_sites {
            let frac = expected_site["frac"].as_array().unwrap();
            let target = [
                frac[0].as_f64().unwrap(),
                frac[1].as_f64().unwrap(),
                frac[2].as_f64().unwrap(),
            ];
            let group = groups
                .iter()
                .find(|group| {
                    group.positions.first().is_some_and(|position| {
                        position
                            .frac
                            .iter()
                            .zip(target.iter())
                            .all(|(a, b)| (a - b).abs() < 1e-4)
                    })
                })
                .expect("matching disorder group");
            assert_eq!(group.positions.len(), 1);
            let position = &group.positions[0];
            let occupants = expected_site["occupants"].as_array().unwrap();
            assert_eq!(position.occupants.len(), occupants.len());
            for expected_occupant in occupants {
                let element = expected_occupant["element"].as_str().unwrap();
                let expected_amount = expected_occupant["occupancy"].as_f64().unwrap();
                let found = position
                    .occupants
                    .iter()
                    .find(|occupant| occupant.element == element)
                    .unwrap();
                let error = (found.occupancy - expected_amount).abs();
                worst_occupancy = worst_occupancy.max(error);
                assert!(
                    error <= occupancy_tolerance,
                    "{name}: {element} occupancy {error}"
                );
            }
        }
        let composition = disorder_composition(&structure).unwrap();
        let expected_composition = case["disorder"]["composition"].as_array().unwrap();
        assert_eq!(composition.elements.len(), expected_composition.len());
        for expected in expected_composition {
            let element = expected["element"].as_str().unwrap();
            let expected_amount = expected["amount"].as_f64().unwrap();
            let found = composition
                .elements
                .iter()
                .find(|entry| entry.element == element)
                .unwrap();
            let error = (found.occupancy - expected_amount).abs();
            worst_composition = worst_composition.max(error);
            assert!(
                error <= composition_tolerance,
                "{name}: {element} composition {error}"
            );
        }
        let density = disorder_density(&structure).unwrap();
        let expected_density = case["disorder"]["density"].as_f64().unwrap();
        let relative = ((density - expected_density) / expected_density).abs();
        worst_density = worst_density.max(relative);
        assert!(relative <= density_tolerance, "{name}: density {relative}");
        compared += 1;
    }
    assert!(compared >= 6);
    for (capability, case, metric, value, tolerance) in [
        (
            "derivative_structures",
            "six alloy parents up to 8 atoms per cell",
            "count_mismatches",
            count_mismatches as f64,
            exact,
        ),
        (
            "disorder",
            "six alloy parents",
            "occupancy_absolute",
            worst_occupancy,
            occupancy_tolerance,
        ),
        (
            "disorder",
            "six alloy parents",
            "composition_absolute",
            worst_composition,
            composition_tolerance,
        ),
        (
            "disorder",
            "six alloy parents",
            "density_relative",
            worst_density,
            density_tolerance,
        ),
    ] {
        assert_within(Measurement::new(
            capability,
            case,
            "L2/L3",
            "enumlib 2.0.6, pymatgen 2026.10.24 and Hart-Forcade tables",
            metric,
            value,
            tolerance,
        ));
    }
}

fn assert_within(measurement: Measurement) {
    let recorded = record(measurement);
    assert!(
        recorded.passed,
        "{} on {}: {} = {} exceeds {}",
        recorded.capability, recorded.case, recorded.metric, recorded.measured, recorded.tolerance
    );
}

#[test]
fn ewald_ordering_ranking_matches_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/derivatives_enumlib.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("ewald_absolute").unwrap();
    let case = reference
        .cases
        .iter()
        .find(|case| case["name"] == "ewald-orderings")
        .expect("ordering case");
    let file = case["file"].as_str().unwrap();
    let text = std::fs::read_to_string(repository.join(file)).unwrap();
    let structure = read_cif(&text).unwrap();
    let orderings = orderings(&structure, &OrderingOptions::default()).unwrap();
    let expected = case["energies_ev"].as_array().unwrap();
    assert_eq!(orderings.len(), expected.len());
    let mut worst = 0.0_f64;
    for (index, (ordering, expected)) in orderings.iter().zip(expected).enumerate() {
        let expected = expected.as_f64().unwrap();
        let energy = ordering.energy.expect("neutral ordering");
        let error = (energy - expected).abs();
        worst = worst.max(error);
        assert!(
            error <= tolerance,
            "ordering {index}: {energy} vs pymatgen {expected} ({error})"
        );
        assert_eq!(ordering.assignment.len(), 4);
        assert_eq!(
            ordering
                .assignment
                .iter()
                .filter(|species| species.as_str() == "Na")
                .count(),
            2
        );
        assert_eq!(
            ordering
                .assignment
                .iter()
                .filter(|species| species.as_str() == "Ca")
                .count(),
            2
        );
    }
    assert_within(Measurement::new(
        "orderings",
        file,
        "L2",
        "pymatgen 2026.10.24 OrderDisorderedStructureTransformation",
        "energy_absolute_eV",
        worst,
        tolerance,
    ));
}
