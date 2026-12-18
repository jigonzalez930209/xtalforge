//! Bond-valence sums and oxidation states against pymatgen (Task 24.4.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_analysis::{BvsOptions, bond_valence_sums, oxidation_states};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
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

fn structure(case: &serde_json::Value) -> Structure {
    let rows = case["lattice"].as_array().unwrap();
    let mut matrix = [[0.0; 3]; 3];
    for (row, values) in matrix.iter_mut().zip(rows) {
        let values = values.as_array().unwrap();
        for (value, item) in row.iter_mut().zip(values) {
            *value = number(item);
        }
    }
    let mut builder = StructureBuilder::new(
        case["slug"].as_str().unwrap(),
        Lattice::new(matrix).unwrap(),
    );
    for site in case["sites"].as_array().unwrap() {
        let frac = site["frac"].as_array().unwrap();
        let element = site["element"].as_str().unwrap();
        builder = builder.site(
            Site::new(
                element,
                element,
                [number(&frac[0]), number(&frac[1]), number(&frac[2])],
            )
            .unwrap(),
        );
    }
    builder.build().unwrap()
}

#[test]
fn bond_valence_and_oxidation_states_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/local/bond_valence.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let materials = reference.cases[0]["materials"].as_array().unwrap();
    assert_eq!(materials.len(), 35);
    let options = BvsOptions {
        cutoff: 5.0,
        scale: 1.0,
    };
    let mut worst_bvs = 0.0_f64;
    let mut state_mismatches = 0usize;
    let mut mismatched_slugs = Vec::new();
    let mut compared_states = 0usize;
    for material in materials {
        let structure = structure(material);
        let report = bond_valence_sums(&structure, &options).unwrap();
        assert_eq!(
            report.sites.len(),
            material["sites"].as_array().unwrap().len()
        );
        for (site, expected) in report
            .sites
            .iter()
            .zip(material["sites"].as_array().unwrap())
        {
            worst_bvs = worst_bvs.max((site.bvs - number(&expected["bvs"])).abs());
        }
        let Some(states) = material["states"].as_array() else {
            continue;
        };
        compared_states += 1;
        let oxidation = oxidation_states(&structure, &options).unwrap();
        let actual = oxidation
            .sites
            .iter()
            .map(|site| site.state)
            .collect::<Vec<_>>();
        let expected = states
            .iter()
            .map(|state| state.as_i64().unwrap() as i32)
            .collect::<Vec<_>>();
        if actual != expected {
            state_mismatches += 1;
            mismatched_slugs.push(material["slug"].as_str().unwrap_or("?"));
        }
        if material["slug"] == "fe3o4" {
            let mut counts: BTreeMap<i32, usize> = BTreeMap::new();
            for site in &oxidation.sites {
                if site.element == "Fe" {
                    *counts.entry(site.state).or_insert(0) += 1;
                }
            }
            assert_eq!(counts.get(&2), Some(&8));
            assert_eq!(counts.get(&3), Some(&16));
            let average = oxidation.average_by_element["Fe"];
            assert!((average - 8.0 / 3.0).abs() <= 1e-3, "Fe average {average}");
        }
    }
    let _ = record(Measurement::new(
        "bond_valence_sums",
        "35 catalogue materials",
        "L2",
        "pymatgen 2026.10.24",
        "max BVS error v.u.",
        worst_bvs,
        1e-4,
    ));
    let _ = record(Measurement::new(
        "oxidation_states",
        "24 pymatgen-assignable materials",
        "L2",
        "pymatgen 2026.10.24",
        "site-state mismatches",
        state_mismatches as f64,
        0.5,
    ));
    assert!(worst_bvs <= 1e-4, "worst BVS error {worst_bvs}");
    assert_eq!(
        state_mismatches, 0,
        "site-state mismatches on {compared_states} materials: {mismatched_slugs:?}"
    );
}
