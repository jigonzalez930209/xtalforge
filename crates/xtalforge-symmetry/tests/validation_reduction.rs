//! Niggli, Delaunay and Minkowski reductions (Task 24.3.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::Lattice;
use xtalforge_io::read_cif;
use xtalforge_symmetry::{Reduction, reduce_lattice, reduce_structure};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn sorted_parameters(lattice: &Lattice) -> [f64; 6] {
    let parameters = lattice.parameters();
    let mut values = [0.0; 6];
    let mut lengths = [parameters[0], parameters[1], parameters[2]];
    let mut angles = [parameters[3], parameters[4], parameters[5]];
    lengths.sort_by(f64::total_cmp);
    angles.sort_by(f64::total_cmp);
    values[..3].copy_from_slice(&lengths);
    values[3..].copy_from_slice(&angles);
    values
}

fn expected(case: &serde_json::Value, key: &str) -> [f64; 6] {
    let values = case[key].as_array().unwrap();
    let mut result = [0.0; 6];
    for (slot, value) in result.iter_mut().zip(values) {
        *slot = value.as_f64().unwrap();
    }
    result
}

fn parameter_error(actual: [f64; 6], expected: [f64; 6]) -> f64 {
    actual
        .iter()
        .zip(expected)
        .map(|(actual, expected)| (actual - expected).abs())
        .fold(0.0, f64::max)
}

#[test]
fn reductions_match_spglib_and_ase() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/reduction.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("length_A").unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    let mut measured = 0usize;
    for case in &reference.cases {
        let slug = case["slug"].as_str().unwrap();
        let kind = case["kind"].as_str().unwrap();
        let lattice = {
            let mut matrix = [[0.0; 3]; 3];
            for row in 0..3 {
                for column in 0..3 {
                    matrix[row][column] = case["lattice"][row][column].as_f64().unwrap();
                }
            }
            Lattice::new(matrix).unwrap()
        };
        let structure = if kind == "material" {
            let file = format!("tests/materials/{slug}.cif");
            let text = std::fs::read_to_string(repository.join(file)).unwrap();
            Some(read_cif(&text).unwrap())
        } else {
            None
        };
        for (name, reduction, key) in [
            ("niggli", Reduction::Niggli, "niggli"),
            ("delaunay", Reduction::Delaunay, "delaunay"),
            ("minkowski", Reduction::Minkowski, "minkowski"),
        ] {
            let (reduced, _) = reduce_lattice(&lattice, reduction).unwrap();
            let comparison = if name == "minkowski" {
                let (canonical, _) = reduce_lattice(&reduced, Reduction::Niggli).unwrap();
                sorted_parameters(&canonical)
            } else {
                sorted_parameters(&reduced)
            };
            let expected = if name == "minkowski" {
                expected(case, "niggli")
            } else {
                expected(case, key)
            };
            let error = parameter_error(comparison, expected);
            worst = worst.max(error);
            measured += 1;
            if error > tolerance {
                failures.push(format!("{slug} {name}: {error:.3e}"));
            }
            if let Some(structure) = &structure {
                let reduced = reduce_structure(structure, reduction).unwrap();
                let comparison = if name == "minkowski" {
                    let (canonical, _) =
                        reduce_lattice(reduced.structure.lattice(), Reduction::Niggli).unwrap();
                    sorted_parameters(&canonical)
                } else {
                    sorted_parameters(reduced.structure.lattice())
                };
                let error = parameter_error(comparison, expected);
                worst = worst.max(error);
                if error > tolerance {
                    failures.push(format!("{slug} {name} structure: {error:.3e}"));
                }
            }
        }
    }
    let _ = record(Measurement::new(
        "reduction",
        "catalogue and generated cells",
        "L2",
        "spglib 2.8.0, ASE 3.29.0",
        "max_parameter_error",
        worst,
        tolerance,
    ));
    assert!(
        measured >= 30_000,
        "expected all three algorithms on 10k cells"
    );
    assert!(
        failures.is_empty(),
        "{} reductions differ (worst {worst:.3e}):\n{}",
        failures.len(),
        failures.join("\n")
    );
}
