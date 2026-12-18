//! Molecular point groups against pymatgen (Tasks 24.1.4 and 24.3.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_symmetry::molecular_point_group;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn parse_xyz(text: &str) -> Vec<(String, [f64; 3])> {
    let mut lines = text.lines();
    let count = lines.next().unwrap().trim().parse::<usize>().unwrap();
    lines.next().unwrap();
    let mut points = Vec::with_capacity(count);
    for line in lines.take(count) {
        let mut parts = line.split_whitespace();
        let element = parts.next().unwrap().to_owned();
        let x = parts.next().unwrap().parse().unwrap();
        let y = parts.next().unwrap().parse().unwrap();
        let z = parts.next().unwrap().parse().unwrap();
        points.push((element, [x, y, z]));
    }
    points
}

#[test]
fn molecular_point_groups_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/molecules.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("point_group_tolerance_A").unwrap();
    assert_eq!(reference.cases.len(), 17);
    let mut failures = Vec::new();
    let mut experimental = 0usize;
    let mut linear = 0usize;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let file = case["file"].as_str().unwrap();
        let expected = case["schoenflies"].as_str().unwrap();
        if case["source"] == "NIST CCCBDB experimental geometry" {
            experimental += 1;
            let citation = &case["citation"];
            let database = citation["database"].as_str().unwrap();
            assert!(database.contains("CCCBDB"), "{name}: database");
            let url = citation["url"].as_str().unwrap();
            assert!(
                url.starts_with("https://cccbdb.nist.gov/exp2x.asp?casno="),
                "{name}: citation URL {url}"
            );
            assert!(!citation["reference"].as_str().unwrap().is_empty());
            assert!(!citation["text"].as_str().unwrap().is_empty());
            assert!(citation.get("doi").is_some(), "{name}: DOI slot");
        }
        if expected == "D*h" || expected == "C*v" {
            linear += 1;
        }
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let points = parse_xyz(&text);
        assert_eq!(points.len(), case["n_atoms"].as_u64().unwrap() as usize);
        let group = molecular_point_group(&points, tolerance)
            .unwrap_or_else(|error| panic!("{name}: {error}"));
        let passed = group.schoenflies.eq_ignore_ascii_case(expected);
        if expected == "D*h" {
            assert_eq!(group.order, 0, "{name}: infinite linear order");
            assert!(group.has_inversion, "{name}: D*h has inversion");
        }
        if expected == "C*v" {
            assert_eq!(group.order, 0, "{name}: infinite linear order");
            assert!(!group.has_inversion, "{name}: C*v has no inversion");
        }
        let _ = record(Measurement::new(
            "molecular_point_group",
            name,
            "L2",
            "pymatgen 2026.10.24",
            "symbol_exact",
            if passed { 0.0 } else { 1.0 },
            reference.tolerance("symbol_exact").unwrap(),
        ));
        if !passed {
            failures.push(format!("{name}: {} vs {expected}", group.schoenflies));
        }
    }
    assert_eq!(experimental, 12, "CCCBDB experimental geometries");
    assert_eq!(linear, 2, "CO2 D*h and HCN C*v");
    assert!(
        failures.is_empty(),
        "{} point groups differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
