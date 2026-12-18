//! Interpolation against pymatgen (Task 24.4.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Lattice, Site, Structure, StructureBuilder, interpolate};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn number(value: &serde_json::Value) -> f64 {
    value.as_f64().expect("number")
}

fn lattice(case: &serde_json::Value) -> Lattice {
    let rows = case["lattice"].as_array().unwrap();
    let mut matrix = [[0.0; 3]; 3];
    for (row, values) in matrix.iter_mut().zip(rows) {
        for (value, item) in row.iter_mut().zip(values.as_array().unwrap()) {
            *value = number(item);
        }
    }
    Lattice::new(matrix).unwrap()
}

fn structure(case: &serde_json::Value, coordinates: &serde_json::Value, name: &str) -> Structure {
    let mut builder = StructureBuilder::new(name, lattice(case));
    for (index, element) in case["elements"].as_array().unwrap().iter().enumerate() {
        let frac = coordinates[index].as_array().unwrap();
        builder = builder.site(
            Site::new(
                element.as_str().unwrap(),
                element.as_str().unwrap(),
                [number(&frac[0]), number(&frac[1]), number(&frac[2])],
            )
            .unwrap(),
        );
    }
    builder.build().unwrap()
}

fn wrapped(delta: f64) -> f64 {
    delta - delta.round()
}

#[test]
fn interpolation_matches_pymatgen_with_periodic_wrapping() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/interpolate.json")).unwrap();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let first = structure(case, &case["start"], "start");
        let second = structure(case, &case["end"], "end");
        let images = case["images"].as_u64().unwrap() as u32;
        let frames = interpolate(&first, &second, images).unwrap();
        assert_eq!(frames.len(), case["frames"].as_array().unwrap().len());
        for (frame, expected) in frames.iter().zip(case["frames"].as_array().unwrap()) {
            assert_eq!(frame.sites().len(), expected.as_array().unwrap().len());
            for (site, expected) in frame.sites().iter().zip(expected.as_array().unwrap()) {
                let expected = expected.as_array().unwrap();
                for (index, value) in site.frac().iter().enumerate() {
                    worst = worst.max(wrapped(value - number(&expected[index])).abs());
                }
            }
        }
    }
    let _ = record(Measurement::new(
        "interpolate",
        "linear and periodic pymatgen cases",
        "L2",
        "pymatgen 2026.10.24",
        "max fractional error",
        worst,
        1e-12,
    ));
    assert!(worst <= 1e-12, "worst fractional error {worst}");
}

#[test]
fn interpolation_rejects_invalid_ends() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/interpolate.json")).unwrap();
    let case = &reference.cases[0];
    let first = structure(case, &case["start"], "start");
    assert!(interpolate(&first, &first, 0).is_err());
    let mut different = first.sites().to_vec();
    if let Some(site) = different.first_mut() {
        *site = Site::new("X", "X", site.frac()).unwrap();
    }
    let mut builder = StructureBuilder::new("other", *first.lattice());
    for site in different {
        builder = builder.site(site);
    }
    assert!(interpolate(&first, &builder.build().unwrap(), 2).is_err());
}
