//! Magnetic space groups and mCIF expansion against spglib/MAGNDATA (Task 24.3.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::elements::element_by_z;
use xtalforge_core::{Lattice, MagneticMoment, Site, StructureBuilder};
use xtalforge_io::{expand_magnetic_asymmetric_unit, read_mcif, write_mcif};
use xtalforge_symmetry::{MagneticDataset, detect_magnetic_symmetry};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn operation_keys(dataset: &MagneticDataset) -> Vec<String> {
    let mut keys = dataset
        .operations
        .iter()
        .map(|operation| {
            let rotation = operation
                .rotation
                .iter()
                .flatten()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(",");
            let translation = operation
                .translation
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
            format!(
                "{rotation}|{translation}|{}",
                u8::from(operation.time_reversal)
            )
        })
        .collect::<Vec<_>>();
    keys.sort();
    keys
}

fn build_synthetic(case: &serde_json::Value) -> xtalforge_core::Structure {
    let lattice = Lattice::new(
        case["synthetic"]["lattice"]
            .as_array()
            .unwrap()
            .iter()
            .map(|row| {
                let row = row.as_array().unwrap();
                [
                    row[0].as_f64().unwrap(),
                    row[1].as_f64().unwrap(),
                    row[2].as_f64().unwrap(),
                ]
            })
            .collect::<Vec<_>>()
            .try_into()
            .unwrap(),
    )
    .unwrap();
    let positions = case["synthetic"]["positions"].as_array().unwrap();
    let moments = case["synthetic"]["moments"].as_array().unwrap();
    let mut builder = StructureBuilder::new(case["name"].as_str().unwrap(), lattice);
    for (index, (position, moment)) in positions.iter().zip(moments).enumerate() {
        let position = position.as_array().unwrap();
        let moment = moment.as_array().unwrap();
        let site = Site::new(
            format!("Fe{}", index + 1),
            "Fe",
            [
                position[0].as_f64().unwrap(),
                position[1].as_f64().unwrap(),
                position[2].as_f64().unwrap(),
            ],
        )
        .unwrap()
        .with_magnetic_moment(
            MagneticMoment::vector([
                moment[0].as_f64().unwrap(),
                moment[1].as_f64().unwrap(),
                moment[2].as_f64().unwrap(),
            ])
            .unwrap(),
        );
        builder = builder.site(site);
    }
    builder.build().unwrap()
}

#[test]
fn magnetic_groups_and_mcif_expansion_match_spglib_and_magndata() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/magnetism/magndata.json")).unwrap();
    assert_eq!(reference.cases.len(), 50);
    let mut failures = Vec::new();
    let mut worst_moment = 0.0_f64;
    let mut compared = 0;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let structure = if case.get("synthetic").is_some() {
            build_synthetic(case)
        } else {
            let text =
                std::fs::read_to_string(repository.join(case["file"].as_str().unwrap())).unwrap();
            let asymmetric = read_mcif(&text).unwrap();
            let round_trip = read_mcif(&write_mcif(&asymmetric).unwrap()).unwrap();
            if round_trip.sites().len() != asymmetric.sites().len() {
                failures.push(format!("{name}: mCIF round trip lost sites"));
            }
            for (expected, actual) in asymmetric.sites().iter().zip(round_trip.sites()) {
                if expected.magnetic_moment() != actual.magnetic_moment() {
                    failures.push(format!("{name}: mCIF round trip changed a moment"));
                }
            }
            expand_magnetic_asymmetric_unit(&asymmetric).unwrap()
        };
        let dataset = detect_magnetic_symmetry(&structure, 1e-3).unwrap();
        let expected_bns = case["bns_number"].as_str().unwrap();
        if dataset.bns_number != expected_bns {
            failures.push(format!(
                "{name}: BNS {}, expected {expected_bns}",
                dataset.bns_number
            ));
        }
        let expected_operations = case["operations"].as_array().unwrap();
        let actual_operations = operation_keys(&dataset);
        let expected_operations = expected_operations
            .iter()
            .map(|value| value.as_str().unwrap().to_owned())
            .collect::<Vec<_>>();
        if actual_operations != expected_operations {
            failures.push(format!(
                "{name}: {} operations, expected {}",
                actual_operations.len(),
                expected_operations.len()
            ));
        }
        if dataset.operations.len() != case["n_operations"].as_u64().unwrap() as usize {
            failures.push(format!("{name}: operation count differs"));
        }
        let time_reversal = dataset
            .operations
            .iter()
            .filter(|operation| operation.time_reversal)
            .count();
        if time_reversal != case["n_time_reversal"].as_u64().unwrap() as usize {
            failures.push(format!("{name}: time-reversal count differs"));
        }
        let expected_atoms = case["atoms"].as_array().unwrap();
        if structure.sites().len() != expected_atoms.len() {
            failures.push(format!(
                "{name}: {} expanded sites, expected {}",
                structure.sites().len(),
                expected_atoms.len()
            ));
        }
        for expected in expected_atoms {
            let element = expected["element"].as_str().unwrap();
            let position = expected["frac"].as_array().unwrap();
            let moment = expected["moment"].as_array().unwrap();
            let position = [
                position[0].as_f64().unwrap(),
                position[1].as_f64().unwrap(),
                position[2].as_f64().unwrap(),
            ];
            let moment = [
                moment[0].as_f64().unwrap(),
                moment[1].as_f64().unwrap(),
                moment[2].as_f64().unwrap(),
            ];
            let mut best: Option<(f64, f64)> = None;
            for site in structure.sites() {
                if site.element() != element {
                    continue;
                }
                let distance = structure.lattice().distance(site.frac(), position);
                if distance > 1e-4 {
                    continue;
                }
                let actual = site
                    .magnetic_moment()
                    .map_or([0.0; 3], |value| value.components());
                let error = actual
                    .iter()
                    .zip(moment.iter())
                    .map(|(first, second)| (first - second).abs())
                    .fold(0.0_f64, f64::max);
                if best.is_none_or(|(current, _)| error < current) {
                    best = Some((error, distance));
                }
            }
            match best {
                Some((error, _)) => {
                    worst_moment = worst_moment.max(error);
                    if error > 1e-4 {
                        failures.push(format!("{name}: moment error {error:.3e} at {position:?}"));
                    }
                }
                None => failures.push(format!(
                    "{name}: no expanded {element} site at {position:?}"
                )),
            }
        }
        compared += 1;
    }
    let _ = record(Measurement::new(
        "detect_magnetic_symmetry",
        "MAGNDATA and synthetic non-collinear",
        "L2",
        "spglib 2.8.0",
        "max_moment_error_muB",
        worst_moment,
        1e-4,
    ));
    assert!(
        failures.is_empty(),
        "{} magnetic checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert_eq!(compared, 50);
}

#[test]
fn non_collinear_synthetic_case_keeps_vector_moments() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/magnetism/magndata.json")).unwrap();
    let case = reference
        .cases
        .iter()
        .find(|case| case["name"] == "tetragonal_4")
        .expect("tetragonal case");
    let structure = build_synthetic(case);
    let dataset = detect_magnetic_symmetry(&structure, 1e-3).unwrap();
    assert_eq!(dataset.bns_number, "86.73");
    assert_eq!(dataset.operations.len(), 16);
    assert_eq!(
        dataset
            .operations
            .iter()
            .filter(|operation| operation.time_reversal)
            .count(),
        8
    );
    let expected = element_by_z(26).unwrap();
    assert_eq!(structure.sites()[0].element(), expected.symbol);
}
