//! Derived elastic moduli against pymatgen (Task 24.7.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_ff::ElasticTensor;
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
fn derived_moduli_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/elastic.json")).unwrap();
    let tolerance = reference.tolerance("relative").unwrap();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let rows = case["stiffness"].as_array().unwrap();
        let mut stiffness = [[0.0; 6]; 6];
        for (row, values) in stiffness.iter_mut().zip(rows) {
            for (value, item) in row.iter_mut().zip(values.as_array().unwrap()) {
                *value = item.as_f64().unwrap();
            }
        }
        let tensor = ElasticTensor::from_stiffness(stiffness).unwrap();
        for (actual, expected) in [
            (tensor.bulk_modulus_voigt, "bulk_voigt"),
            (tensor.bulk_modulus_reuss, "bulk_reuss"),
            (tensor.bulk_modulus_hill, "bulk_hill"),
            (tensor.shear_modulus_voigt, "shear_voigt"),
            (tensor.shear_modulus_reuss, "shear_reuss"),
            (tensor.shear_modulus_hill, "shear_hill"),
            (tensor.young_modulus, "young_gpa"),
            (tensor.poisson_ratio, "poisson"),
        ] {
            let error = relative(actual, case[expected].as_f64().unwrap());
            worst = worst.max(error);
            assert!(error <= tolerance, "{} {expected}: {error}", case["name"]);
        }
        let _ = record(Measurement::new(
            "elastic_tensor",
            case["name"].as_str().unwrap(),
            "L2",
            "pymatgen 2026.10.24 ElasticTensor",
            "max_relative_error",
            worst,
            tolerance,
        ));
    }
    assert!(worst <= tolerance, "worst derived-moduli error {worst}");
}
