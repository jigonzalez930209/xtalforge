//! RASPA export self-consistency (Task 23.2.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::path::Path;
use xtalforge_io::read_structure;
use xtalforge_mof::raspa_input;

fn structure() -> xtalforge_core::Structure {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("corpus").is_dir())
        .unwrap();
    let text = std::fs::read_to_string(root.join("tests/corpus/prepared/MOF-5.cif")).unwrap();
    read_structure(&text, "cif").unwrap()
}

fn pseudo_types(text: &str) -> (BTreeSet<String>, f64) {
    let mut types = BTreeSet::new();
    let mut charge = 0.0;
    for line in text.lines() {
        if line.starts_with('#') || line.trim().is_empty() {
            continue;
        }
        let fields = line.split_whitespace().collect::<Vec<_>>();
        if fields.len() > 6 && fields[1] == "yes" {
            types.insert(fields[0].to_owned());
            charge += fields[6].parse::<f64>().unwrap_or(0.0);
        }
    }
    (types, charge)
}

#[test]
fn the_export_has_the_raspa_layout_and_cross_terms() {
    let files = raspa_input(&structure(), "CO2", 298.0, 1.0).unwrap();
    let layout = files.directory_layout();
    for required in [
        "simulation.input",
        "framework.cif",
        "force_field.def",
        "force_field_mixing_rules.def",
        "forcefield/local/force_field.def",
        "forcefield/local/force_field_mixing_rules.def",
        "pseudo_atoms.def",
        "forcefield/local/pseudo_atoms.def",
        "structures/framework.cif",
        "molecules/CO2.def",
        "CO2.def",
    ] {
        assert!(
            layout.iter().any(|(path, _)| path == required),
            "missing {required}"
        );
    }
    assert!(
        files
            .simulation_input
            .contains("Forcefield                  Local")
    );
    assert!(files.simulation_input.contains("MoleculeDefinition Local"));
    assert!(
        files
            .simulation_input
            .contains("ExternalPressure            100000")
    );
    assert!(files.simulation_input.contains("UnitCells"));
    assert!(!files.molecule_definitions.is_empty());

    let (types, charge) = pseudo_types(&files.pseudo_atoms);
    assert!(charge.abs() <= 1e-9, "pseudo-atom charge sum {charge}");
    for kind in &types {
        assert!(
            files.mixing_rules.contains(kind),
            "no self interaction for {kind}"
        );
        assert!(
            files.framework_cif.contains(kind) || kind.contains("_CO2"),
            "type {kind} is missing from the framework CIF"
        );
    }
    for text in files.molecule_definitions.values() {
        for kind in types.iter().filter(|kind| kind.contains("_CO2")) {
            assert!(text.contains(kind.as_str()), "molecule misses {kind}");
        }
    }
    let cross = files
        .force_field
        .lines()
        .filter(|line| line.contains("lennard-jones"))
        .count();
    assert!(cross > types.len(), "cross terms are missing");
}

#[test]
fn invalid_pressure_and_temperature_are_rejected() {
    let structure = structure();
    assert!(raspa_input(&structure, "CO2", 298.0, 0.0).is_err());
    assert!(raspa_input(&structure, "CO2", -1.0, 1.0).is_err());
    assert!(raspa_input(&structure, "missing", 298.0, 1.0).is_err());
}
