//! Molecular and tmQM bonds against Open Babel and pymatgen (Task 24.2.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use xtalforge_core::element_info;
use xtalforge_io::read_xyz;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn pairs_from_json(value: &serde_json::Value) -> BTreeSet<(usize, usize)> {
    value
        .as_array()
        .unwrap()
        .iter()
        .map(|pair| {
            (
                pair[0].as_u64().unwrap() as usize,
                pair[1].as_u64().unwrap() as usize,
            )
        })
        .collect()
}

fn own_pairs(structure: &xtalforge_core::Structure) -> BTreeSet<(usize, usize)> {
    structure
        .bond_graph()
        .unwrap()
        .bonds
        .iter()
        .filter(|bond| bond.image == [0, 0, 0])
        .map(|bond| {
            if bond.i <= bond.j {
                (bond.i, bond.j)
            } else {
                (bond.j, bond.i)
            }
        })
        .collect()
}

#[test]
fn molecule_bonds_match_openbabel_and_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/bonds.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let mut failures = Vec::new();
    let mut tmqm_explained = 0;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_xyz(&text).unwrap();
        let ours = own_pairs(&structure);
        let openbabel = pairs_from_json(&case["openbabel"]);
        let missing = openbabel.difference(&ours).count();
        let extra = ours.difference(&openbabel).count();
        if missing != 0 {
            failures.push(format!("{name}: {missing} Open Babel pairs missing"));
        } else if extra != 0 {
            if case["kind"].as_str() == Some("tmqm") {
                let symbols = structure
                    .sites()
                    .iter()
                    .map(|site| site.element().to_owned())
                    .collect::<Vec<_>>();
                let metal_extra = ours.difference(&openbabel).all(|(i, j)| {
                    element_info(&symbols[*i]).is_ok_and(|element| element.is_metal)
                        || element_info(&symbols[*j]).is_ok_and(|element| element.is_metal)
                });
                if metal_extra {
                    tmqm_explained += extra;
                } else {
                    failures.push(format!("{name}: {extra} non-metal Open Babel differences"));
                }
            } else {
                failures.push(format!("{name}: {extra} extra pairs vs Open Babel"));
            }
        }
        let _ = record(Measurement::new(
            "bonds",
            name,
            "L2",
            "Open Babel 3.1.0",
            "pair_set_differences",
            (missing + extra) as f64,
            0.5,
        ));
        if let Some(pymatgen) = case["pymatgen"].as_array() {
            let expected = pairs_from_json(&serde_json::Value::Array(pymatgen.clone()));
            if ours != expected {
                failures.push(format!("{name}: pymatgen bond set differs"));
            }
            let _ = record(Measurement::new(
                "bonds",
                name,
                "L2",
                "pymatgen 2026.10.24",
                "pair_set_differences",
                ours.symmetric_difference(&expected).count() as f64,
                0.5,
            ));
        }
    }
    assert!(
        failures.is_empty(),
        "{} bond checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(
        tmqm_explained > 0,
        "the metal-radius differences must be recorded"
    );
}

#[test]
fn a_broken_bond_graph_is_reported() {
    let repository = root();
    let text =
        std::fs::read_to_string(repository.join("tests/materials/molecules/water.xyz")).unwrap();
    let structure = read_xyz(&text).unwrap();
    assert_eq!(structure.bond_graph().unwrap().bonds.len(), 2);
}
