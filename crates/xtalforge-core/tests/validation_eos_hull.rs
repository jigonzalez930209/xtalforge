//! EOS and convex-hull validation against pymatgen and ASE (Task 24.6.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_core::{EosKind, EosPoint, PhaseEntry, convex_hull, fit_eos};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn relative(actual: f64, expected: f64) -> f64 {
    if expected == 0.0 {
        actual.abs()
    } else {
        ((actual - expected) / expected).abs()
    }
}

#[test]
fn eos_fits_match_pymatgen_and_ase() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/eos_hull.json")).unwrap();
    let tolerance = reference.tolerance("eos_relative").unwrap();
    let mut worst = 0.0_f64;
    for case in reference.extra["eos"].as_array().unwrap() {
        let kind = match case["name"].as_str().unwrap() {
            "birchmurnaghan" => EosKind::BirchMurnaghan,
            "vinet" => EosKind::Vinet,
            "murnaghan" => EosKind::Murnaghan,
            other => panic!("unknown EOS {other}"),
        };
        let volumes = case["volumes"].as_array().unwrap();
        let energies = case["energies"].as_array().unwrap();
        let points: Vec<EosPoint> = volumes
            .iter()
            .zip(energies)
            .map(|(volume, energy)| EosPoint {
                volume: volume.as_f64().unwrap(),
                energy: energy.as_f64().unwrap(),
            })
            .collect();
        let fit = fit_eos(&points, kind).unwrap();
        for tool in ["pymatgen", "ase"] {
            let expected = &case[tool];
            let errors = [
                relative(fit.v0, expected["v0"].as_f64().unwrap()),
                relative(fit.e0, expected["e0"].as_f64().unwrap()),
                relative(fit.b0, expected["b0_gpa"].as_f64().unwrap()),
                relative(fit.b0_prime, expected["b0_prime"].as_f64().unwrap()),
            ];
            for error in errors {
                worst = worst.max(error);
                assert!(
                    error <= tolerance,
                    "{} {tool}: relative error {error}",
                    case["name"]
                );
            }
        }
    }
    let _ = record(Measurement::new(
        "eos_fit",
        "three forms, 11 points each",
        "L2",
        "pymatgen 2026.10.24 and ASE 3.29.0",
        "max_relative_parameter_error",
        worst,
        tolerance,
    ));
}

#[test]
fn convex_hull_matches_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/eos_hull.json")).unwrap();
    let tolerance = reference.tolerance("hull_absolute").unwrap();
    let cases = reference.extra["hull"].as_array().unwrap();
    let entries: Vec<PhaseEntry> = cases
        .iter()
        .map(|case| PhaseEntry {
            name: case["name"].as_str().unwrap().to_owned(),
            composition: case["composition"]
                .as_object()
                .unwrap()
                .iter()
                .map(|(element, amount)| (element.clone(), amount.as_f64().unwrap()))
                .collect::<BTreeMap<_, _>>(),
            energy: case["energy"].as_f64().unwrap(),
        })
        .collect();
    let hull = convex_hull(&entries, None).unwrap();
    let mut worst = 0.0_f64;
    for (point, case) in hull.points.iter().zip(cases) {
        let expected = case["energy_above_hull"].as_f64().unwrap();
        let error = (point.distance - expected).abs();
        worst = worst.max(error);
        assert!(error <= tolerance, "{}: hull distance {error}", point.name);
        let expected_decomposition = case["decomposition"].as_array().unwrap();
        if expected_decomposition.len() > 1 {
            let mut actual = point
                .decomposition
                .iter()
                .map(|(index, weight)| (entries[*index].name.clone(), *weight))
                .collect::<Vec<_>>();
            let mut expected = expected_decomposition
                .iter()
                .map(|item| {
                    (
                        item["name"].as_str().unwrap().to_owned(),
                        item["fraction"].as_f64().unwrap(),
                    )
                })
                .collect::<Vec<_>>();
            actual.sort_by(|left, right| left.0.cmp(&right.0));
            expected.sort_by(|left, right| left.0.cmp(&right.0));
            assert_eq!(
                actual.len(),
                expected.len(),
                "{}: decomposition",
                point.name
            );
            for ((actual_name, actual_weight), (expected_name, expected_weight)) in
                actual.iter().zip(&expected)
            {
                assert_eq!(actual_name, expected_name, "{}: decomposition", point.name);
                assert!(
                    (actual_weight - expected_weight).abs() <= tolerance,
                    "{}: decomposition weight {} vs {expected_weight}",
                    point.name,
                    actual_weight
                );
            }
        }
    }
    let _ = record(Measurement::new(
        "convex_hull",
        "six synthetic A-B phases",
        "L2",
        "pymatgen 2026.10.24 PhaseDiagram",
        "max_absolute_hull_error_ev_per_atom",
        worst,
        tolerance,
    ));
}
