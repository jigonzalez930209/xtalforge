//! Cell and lattice geometry against gemmi, ASE and pymatgen (Task 24.2.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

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

fn relative(actual: f64, expected: f64) -> f64 {
    (actual - expected).abs() / expected.abs().max(1e-12)
}

#[test]
fn cell_geometry_matches_every_reference_tool() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/cell_geometry.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let length_tolerance = reference.tolerance("length_A").unwrap();
    let angle_tolerance = reference.tolerance("angle_deg").unwrap();
    let volume_tolerance = reference.tolerance("volume_relative").unwrap();
    let mut worst_volume = 0.0_f64;
    let mut worst_reciprocal_volume = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let [a, b, c, alpha, beta, gamma] = structure.lattice().parameters();
        let volume = structure.lattice().volume();
        for tool in ["gemmi", "ase", "pymatgen"] {
            let Some(expected) = case.get(tool).filter(|value| !value.is_null()) else {
                continue;
            };
            for (name, actual, tolerance) in [
                ("a", a, length_tolerance),
                ("b", b, length_tolerance),
                ("c", c, length_tolerance),
                ("alpha", alpha, angle_tolerance),
                ("beta", beta, angle_tolerance),
                ("gamma", gamma, angle_tolerance),
                ("volume", volume, volume_tolerance),
            ] {
                let expected_value = expected[name].as_f64().unwrap();
                let difference = if name == "volume" {
                    relative(actual, expected_value)
                } else {
                    (actual - expected_value).abs()
                };
                if name == "volume" {
                    worst_volume = worst_volume.max(difference);
                }
                let _ = record(Measurement::new(
                    "cell_geometry",
                    file,
                    "L2",
                    tool,
                    format!("{name} error"),
                    difference,
                    tolerance,
                ));
                assert!(
                    difference <= tolerance,
                    "{file} {tool} {name}: {actual} vs {expected_value} (error {difference:.3e})"
                );
            }
        }
        let reciprocal = structure.lattice().reciprocal(false).unwrap();
        let [ra, rb, rc, ralpha, rbeta, rgamma] = reciprocal.parameters();
        let rvolume = reciprocal.volume();
        for tool in ["gemmi", "ase"] {
            let Some(expected) = case[tool]["reciprocal"].as_object() else {
                continue;
            };
            for (name, actual, tolerance) in [
                ("a", ra, length_tolerance),
                ("b", rb, length_tolerance),
                ("c", rc, length_tolerance),
                ("alpha", ralpha, angle_tolerance),
                ("beta", rbeta, angle_tolerance),
                ("gamma", rgamma, angle_tolerance),
                ("volume", rvolume, volume_tolerance),
            ] {
                let expected_value = expected[name].as_f64().unwrap();
                let difference = if name == "volume" {
                    relative(actual, expected_value)
                } else {
                    (actual - expected_value).abs()
                };
                if name == "volume" {
                    worst_reciprocal_volume = worst_reciprocal_volume.max(difference);
                }
                let _ = record(Measurement::new(
                    "cell_geometry",
                    file,
                    "L2",
                    format!("{tool} reciprocal"),
                    format!("{name} error"),
                    difference,
                    tolerance,
                ));
                assert!(
                    difference <= tolerance,
                    "{file} {tool} reciprocal {name}: {actual} vs {expected_value} \
                     (error {difference:.3e})"
                );
            }
        }
    }
    assert!(worst_volume <= volume_tolerance);
    assert!(worst_reciprocal_volume <= volume_tolerance);
}

#[test]
fn the_reference_records_its_tool_versions() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/cell_geometry.json")).unwrap();
    assert_eq!(
        reference.tool_versions.get("gemmi").map(String::as_str),
        Some("0.7.5")
    );
    assert_eq!(
        reference.tool_versions.get("ase").map(String::as_str),
        Some("3.29.0")
    );
    assert!(reference.cases.len() >= 55);
}
