//! RDF and coordination goldens for the schwarzite builders (Task 24.11.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;
use std::path::{Path, PathBuf};

use xtalforge_build::{ZtcOptions, build_schwarzite, build_ztc};
use xtalforge_core::Structure;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

const CUTOFF: f64 = 1.82;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/schwarzites.json")).unwrap()
}

fn distributions(structure: &Structure) -> (Vec<usize>, f64, Vec<f64>) {
    let p1 = structure.p1().unwrap();
    let count = p1.atoms.len();
    let volume = p1.lattice.volume().abs();
    let density = count as f64 / volume;
    let mut degree = vec![0usize; count];
    let mut values = Vec::new();
    for first in 0..count {
        for second in (first + 1)..count {
            let distance = p1
                .lattice
                .distance(p1.atoms[first].frac, p1.atoms[second].frac);
            values.push(distance);
            if distance < CUTOFF {
                degree[first] += 1;
                degree[second] += 1;
            }
        }
    }
    let mut histogram = vec![0.0_f64; 120];
    let step = 6.0 / 120.0;
    for distance in &values {
        if *distance > 0.0 && *distance < 6.0 {
            histogram[(distance / step) as usize] += 2.0;
        }
    }
    let mut rdf = Vec::with_capacity(histogram.len());
    for (index, value) in histogram.iter().enumerate() {
        let radius = (index as f64 + 0.5) * step;
        let shell = 4.0 * PI * radius * radius * step * density * count as f64;
        rdf.push(value / shell);
    }
    let bonds = values.iter().filter(|value| **value < CUTOFF);
    let count = bonds.clone().count() as f64;
    let mean = bonds.sum::<f64>() / count;
    let mut coordination = vec![0usize; 5];
    for value in &degree {
        coordination[*value.min(&4)] += 1;
    }
    (coordination, mean, rdf)
}

#[test]
fn ztc_and_schwarzite_match_the_recorded_distributions() {
    let reference = fixture();
    let rdf_tolerance = reference.tolerance("rdf_absolute").unwrap();
    let bond_tolerance = reference.tolerance("mean_bond_angstrom").unwrap();
    let mut worst = [0.0_f64; 2];
    for (index, case) in reference.cases.iter().enumerate() {
        let name = case["name"].as_str().unwrap();
        let structure = match name {
            "ztc" => build_ztc(&ZtcOptions::default()).unwrap(),
            "schwarzite" => build_schwarzite(&ZtcOptions::default()).unwrap(),
            other => panic!("unknown schwarzite {other}"),
        };
        assert_eq!(
            structure.sites().len(),
            case["atoms"].as_u64().unwrap() as usize
        );
        let (coordination, mean, rdf) = distributions(&structure);
        let expected = case["coordination"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_u64().unwrap() as usize)
            .collect::<Vec<_>>();
        assert_eq!(coordination, expected, "{name} coordination");
        let three = expected[3] as f64 / expected.iter().sum::<usize>() as f64;
        assert!(three >= 0.97, "{name} three-fold fraction {three}");
        assert!(
            (mean - case["mean_bond"].as_f64().unwrap()).abs() <= bond_tolerance,
            "{name} mean bond {mean}"
        );
        let values = case["rdf"]["values"].as_array().unwrap();
        assert_eq!(rdf.len(), values.len());
        for (actual, expected) in rdf.iter().zip(values) {
            let error = (actual - expected.as_f64().unwrap()).abs();
            worst[index] = worst[index].max(error);
        }
        assert!(
            worst[index] <= rdf_tolerance,
            "{name} RDF error {}",
            worst[index]
        );
    }
    let _ = record(Measurement::new(
        "build_ztc",
        "gyroid 16 samples, 12 A cell",
        "L3",
        "recorded gyroid golden",
        "max_rdf_absolute_error",
        worst[0],
        rdf_tolerance,
    ));
    let _ = record(Measurement::new(
        "build_schwarzite",
        "Schwarz P 16 samples, 12 A cell",
        "L3",
        "recorded Schwarz P golden",
        "max_rdf_absolute_error",
        worst[1],
        rdf_tolerance,
    ));
}
