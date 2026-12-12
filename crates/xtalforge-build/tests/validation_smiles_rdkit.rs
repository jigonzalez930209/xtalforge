//! SMILES graphs against RDKit (Task 24.11.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_build::{SmilesMolecule, from_smiles, parse_smiles};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/smiles_rdkit.json")).unwrap()
}

fn sorted_bonds(graph: &SmilesMolecule) -> Vec<(usize, usize, u64)> {
    let mut bonds = graph
        .bonds
        .iter()
        .map(|bond| {
            let (a, b) = if bond.a <= bond.b {
                (bond.a, bond.b)
            } else {
                (bond.b, bond.a)
            };
            (a, b, (bond.order * 2.0).round() as u64)
        })
        .collect::<Vec<_>>();
    bonds.sort_unstable();
    bonds
}

fn compare(graph: &SmilesMolecule, case: &serde_json::Value, label: &str) -> (usize, usize) {
    let expected_atoms = case["atoms"].as_array().unwrap();
    assert_eq!(
        graph.atoms.len(),
        expected_atoms.len(),
        "{} {label}: atom count",
        case["smiles"]
    );
    let mut atom_errors = 0;
    for (actual, expected) in graph.atoms.iter().zip(expected_atoms) {
        if actual.element != expected["element"].as_str().unwrap()
            || actual.charge != expected["charge"].as_i64().unwrap() as i32
            || actual.aromatic != expected["aromatic"].as_bool().unwrap()
        {
            atom_errors += 1;
        }
    }
    let mut expected_bonds = case["bonds"]
        .as_array()
        .unwrap()
        .iter()
        .map(|bond| {
            let a = bond["a"].as_u64().unwrap() as usize;
            let b = bond["b"].as_u64().unwrap() as usize;
            (
                a.min(b),
                a.max(b),
                (bond["order"].as_f64().unwrap() * 2.0).round() as u64,
            )
        })
        .collect::<Vec<_>>();
    expected_bonds.sort_unstable();
    let actual_bonds = sorted_bonds(graph);
    let bond_errors = if actual_bonds == expected_bonds {
        0
    } else {
        actual_bonds
            .iter()
            .zip(&expected_bonds)
            .filter(|(actual, expected)| actual != expected)
            .count()
            + actual_bonds.len().abs_diff(expected_bonds.len())
    };
    (atom_errors, bond_errors)
}

#[test]
fn smiles_graphs_and_roundtrips_match_rdkit() {
    let reference = fixture();
    let mut worst_atoms = 0usize;
    let mut worst_bonds = 0usize;
    let mut roundtrips = 0usize;
    for case in &reference.cases {
        let smiles = case["smiles"].as_str().unwrap();
        let graph = parse_smiles(smiles).unwrap();
        let (atoms, bonds) = compare(&graph, case, "parse");
        worst_atoms = worst_atoms.max(atoms);
        worst_bonds = worst_bonds.max(bonds);
        assert_eq!(atoms, 0, "{smiles}: atom mismatch");
        assert_eq!(bonds, 0, "{smiles}: bond mismatch");
        if case["roundtrip"].as_bool().unwrap() {
            let sketch = from_smiles(smiles).unwrap();
            let text = sketch.to_smiles().unwrap();
            let roundtrip = parse_smiles(&text).unwrap();
            let (atoms, bonds) = compare(&roundtrip, case, "roundtrip");
            worst_atoms = worst_atoms.max(atoms);
            worst_bonds = worst_bonds.max(bonds);
            assert_eq!(atoms, 0, "{smiles}: roundtrip atom mismatch via {text}");
            assert_eq!(bonds, 0, "{smiles}: roundtrip bond mismatch via {text}");
            roundtrips += 1;
        }
    }
    assert_eq!(
        roundtrips + 0,
        reference.cases.len()
            - reference
                .cases
                .iter()
                .filter(|case| !case["roundtrip"].as_bool().unwrap())
                .count()
    );
    let case_count = reference.cases.len();
    let eligible = reference
        .cases
        .iter()
        .filter(|case| case["roundtrip"].as_bool().unwrap())
        .count();
    let _ = record(Measurement::new(
        "molecule_from_smiles",
        &format!("{case_count} RDKit molecules"),
        "L2",
        "RDKit 2026.9.3 MolFromSmiles",
        "max_atom_mismatches",
        worst_atoms as f64,
        0.0,
    ));
    let _ = record(Measurement::new(
        "molecule_from_smiles",
        &format!("{case_count} RDKit molecules"),
        "L2",
        "RDKit 2026.9.3 MolFromSmiles",
        "max_bond_mismatches",
        worst_bonds as f64,
        0.0,
    ));
    let _ = record(Measurement::new(
        "sketch_roundtrip",
        &format!("{eligible} unbranched RDKit molecules"),
        "L2",
        "RDKit 2026.9.3 MolFromSmiles",
        "roundtrips",
        roundtrips as f64,
        eligible as f64,
    ));
}
