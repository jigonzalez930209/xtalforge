//! Distances, angles and torsions against ASE and RDKit (Task 24.2.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::measure;
use xtalforge_io::read_xyz;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn indices(case: &serde_json::Value) -> Vec<usize> {
    case["indices"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_u64().unwrap() as usize)
        .collect()
}

#[test]
fn distances_angles_and_torsions_match_ase_and_rdkit() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/measures.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let file = case["file"].as_str().unwrap();
        let kind = case["kind"].as_str().unwrap();
        let indices = indices(case);
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_xyz(&text).unwrap();
        let value = match kind {
            "distance" => measure::distance(&structure, indices[0], indices[1]).unwrap(),
            "angle" => measure::angle(&structure, indices[0], indices[1], indices[2]).unwrap(),
            "torsion" => {
                measure::torsion(&structure, indices[0], indices[1], indices[2], indices[3])
                    .unwrap()
            }
            other => panic!("unknown measure {other}"),
        };
        let tolerance_key = case["tolerance_key"].as_str().unwrap_or(match kind {
            "distance" => "distance_A",
            "angle" => "angle_deg",
            _ => "torsion_deg",
        });
        let tolerance = reference.tolerance(tolerance_key).unwrap();
        for (tool, key) in [("ASE 3.29.0", "ase"), ("RDKit 2026.9.3", "rdkit")] {
            let expected = case[key].as_f64().unwrap();
            let difference = (value - expected).abs();
            worst = worst.max(difference);
            let _ = record(Measurement::new(
                "measure",
                format!("{name}/{kind}"),
                "L2",
                tool,
                "absolute error",
                difference,
                tolerance,
            ));
            if difference > tolerance {
                failures.push(format!(
                    "{name}/{kind} {tool}: {value} vs {expected} (error {difference:.3e})"
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} measurements differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(worst <= 1e-7, "worst measurement error {worst:.3e}");
    assert!(reference.cases.len() >= 20);
}

#[test]
fn out_of_range_indices_are_errors() {
    let repository = root();
    let text =
        std::fs::read_to_string(repository.join("tests/materials/molecules/water.xyz")).unwrap();
    let structure = read_xyz(&text).unwrap();
    assert!(measure::distance(&structure, 0, 9).is_err());
    assert!(measure::angle(&structure, 0, 1, 9).is_err());
    assert!(measure::torsion(&structure, 0, 1, 2, 9).is_err());
}
