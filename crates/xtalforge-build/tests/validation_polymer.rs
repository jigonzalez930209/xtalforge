//! Polymer density, composition, clashes and chain bonding (Task 24.11.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_build::{PolymerOptions, build_polymer};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

const CUTOFF: f64 = 1.8;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/polymers.json")).unwrap()
}

fn counts(structure: &xtalforge_core::Structure) -> BTreeMap<String, usize> {
    let mut map = BTreeMap::new();
    for site in structure.sites() {
        *map.entry(site.element().to_owned()).or_insert(0) += 1;
    }
    map
}

#[test]
fn polymers_match_the_density_composition_and_clash_goldens() {
    let reference = fixture();
    let density_tolerance = reference.tolerance("density_relative").unwrap();
    let distance_tolerance = reference.tolerance("distance_angstrom").unwrap();
    let mut worst_density = 0.0_f64;
    for case in &reference.cases {
        let smiles = case["smiles"].as_str().unwrap();
        let monomers = case["monomers"].as_u64().unwrap() as u32;
        let target = case["target_density"].as_f64().unwrap();
        let build = build_polymer(smiles, monomers, &PolymerOptions { density: target }).unwrap();
        let structure = &build.structure;
        assert_eq!(
            structure.sites().len(),
            case["atoms"].as_u64().unwrap() as usize,
            "{smiles}"
        );
        let expected = case["elements"]
            .as_object()
            .unwrap()
            .iter()
            .map(|(element, count)| (element.clone(), count.as_u64().unwrap() as usize))
            .collect::<BTreeMap<_, _>>();
        assert_eq!(counts(structure), expected, "{smiles} composition");
        let density = structure.density().unwrap();
        let recorded = case["density"].as_f64().unwrap();
        assert!(
            (density - recorded).abs() / recorded <= density_tolerance,
            "{smiles} density {density} vs {recorded}"
        );
        if recorded >= 0.99 * target {
            let error = (density - target).abs() / target;
            worst_density = worst_density.max(error);
            assert!(
                error <= 0.01,
                "{smiles} density {density} vs target {target}"
            );
        }
        let p1 = structure.p1().unwrap();
        let mut distances = Vec::new();
        let mut degree = vec![0usize; p1.atoms.len()];
        for first in 0..p1.atoms.len() {
            for second in (first + 1)..p1.atoms.len() {
                let distance = p1
                    .lattice
                    .distance(p1.atoms[first].frac, p1.atoms[second].frac);
                distances.push(distance);
                if distance < CUTOFF {
                    degree[first] += 1;
                    degree[second] += 1;
                }
            }
        }
        let minimum = distances.iter().copied().fold(f64::INFINITY, f64::min);
        let nonbond = distances
            .iter()
            .copied()
            .filter(|value| *value >= CUTOFF)
            .fold(f64::INFINITY, f64::min);
        assert!(
            (minimum - case["min_pair_distance"].as_f64().unwrap()).abs() <= distance_tolerance,
            "{smiles} minimum distance {minimum}"
        );
        assert!(
            (nonbond - case["min_nonbond_distance"].as_f64().unwrap()).abs() <= distance_tolerance,
            "{smiles} non-bonded distance {nonbond}"
        );
        assert!(minimum >= 1.0, "{smiles} clash at {minimum}");
        let bonds = distances.iter().filter(|value| **value < CUTOFF).count();
        assert_eq!(bonds, case["bond_count"].as_u64().unwrap() as usize);
        assert!(
            degree.iter().all(|value| *value == 2),
            "{smiles} chain degree"
        );
        assert!(case["rdkit_valid"].as_bool().unwrap(), "{smiles} RDKit");
        assert!(!case["rdkit_smiles"].as_str().unwrap().is_empty());
        assert!(!build.steps.is_empty());
    }
    let _ = record(Measurement::new(
        "build_polymer",
        "CC, C=C and CCO, ten monomers",
        "L2",
        "target density within 1 % and RDKit chain sanitization",
        "max_density_relative_error",
        worst_density,
        0.01,
    ));
}
