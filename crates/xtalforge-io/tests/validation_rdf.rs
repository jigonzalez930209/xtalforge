//! Radial distribution against ASE (Task 24.4.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::local::{RdfOptions, radial_distribution};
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
fn rdf_matches_ase_on_identical_bins() {
    let repository = root();
    let reference = ReferenceFile::load(repository.join("tests/reference/core/rdf.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("rdf_absolute").unwrap();
    let mut failures = Vec::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap().supercell(2, 2, 2).unwrap();
        let options = RdfOptions {
            r_max: case["r_max"].as_f64().unwrap(),
            bin_width: case["bin_width"].as_f64().unwrap(),
            smoothing: 0,
        };
        let rdf = radial_distribution(&structure, &options).unwrap();
        let expected_r = case["r"].as_array().unwrap();
        let expected = case["rdf"].as_array().unwrap();
        assert_eq!(rdf.total.len(), expected.len());
        let mut worst = 0.0_f64;
        for (index, value) in rdf.total.iter().enumerate() {
            let radius = expected_r[index].as_f64().unwrap();
            worst = worst.max((rdf.r[index] - radius).abs());
            worst = worst.max((value - expected[index].as_f64().unwrap()).abs());
        }
        let _ = record(Measurement::new(
            "radial_distribution",
            file,
            "L2",
            "ASE 3.29.0",
            "max_rdf_absolute",
            worst,
            tolerance,
        ));
        if worst > tolerance {
            failures.push(format!("{file}: worst {worst:.3e}"));
        }
    }
    assert!(
        failures.is_empty(),
        "{} RDFs differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
