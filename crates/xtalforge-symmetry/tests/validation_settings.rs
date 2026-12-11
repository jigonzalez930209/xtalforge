//! Asymmetric-unit round trips and setting changes (Task 24.3.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{
    SetMode, SettingChoice, SpaceGroup, SymmetryOptions, asymmetrize, change_setting,
    detect_symmetry, set_space_group, standardize, to_p1,
};
use xtalforge_testkit::structure::{
    PeriodicAtom, PeriodicStructure, StructureTolerance, compare_structures,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn periodic(structure: &xtalforge_core::Structure) -> PeriodicStructure {
    let p1 = structure.p1().unwrap();
    PeriodicStructure::new(
        p1.lattice.matrix(),
        p1.atoms
            .iter()
            .map(|atom| PeriodicAtom::new(atom.element.clone(), atom.frac))
            .collect(),
    )
    .unwrap()
}

fn round_trip(
    structure: &xtalforge_core::Structure,
    options: SymmetryOptions,
    label: &str,
    failures: &mut Vec<String>,
    worst: &mut f64,
) {
    let asymmetric = asymmetrize(structure, options).unwrap();
    let expanded = to_p1(&asymmetric).unwrap();
    let tolerance = StructureTolerance {
        lattice: 1e-6,
        position: 1e-3,
    };
    let result = compare_structures(&periodic(structure), &periodic(&expanded), &tolerance);
    match result {
        Ok(comparison) => *worst = worst.max(comparison.max_displacement),
        Err(error) => failures.push(format!("{label}: {error}")),
    }
}

#[test]
fn asymmetric_units_expand_back_to_the_catalogue() {
    let repository = root();
    let materials: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(repository.join("tests/materials/materials.json")).unwrap(),
    )
    .unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for material in materials["materials"].as_array().unwrap() {
        let slug = material["slug"].as_str().unwrap();
        let text =
            std::fs::read_to_string(repository.join(material["file"].as_str().unwrap())).unwrap();
        let structure = read_cif(&text).unwrap();
        round_trip(
            &structure,
            SymmetryOptions {
                symprec: 1e-3,
                ..SymmetryOptions::default()
            },
            slug,
            &mut failures,
            &mut worst,
        );
    }
    let _ = record(Measurement::new(
        "asymmetrize",
        "catalogue",
        "L0",
        "to_p1 round trip",
        "max_displacement_A",
        worst,
        1e-3,
    ));
    assert!(
        worst <= 1e-3,
        "worst asymmetric round-trip displacement {worst}"
    );
    assert!(
        failures.is_empty(),
        "{} asymmetric units differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn asymmetric_units_expand_back_to_every_hall_setting() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/hall_settings.json"))
            .unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        round_trip(
            &structure,
            SymmetryOptions {
                symprec: 1e-5,
                ..SymmetryOptions::default()
            },
            file,
            &mut failures,
            &mut worst,
        );
    }
    let _ = record(Measurement::new(
        "asymmetrize",
        "hall settings",
        "L0",
        "to_p1 round trip",
        "max_displacement_A",
        worst,
        1e-3,
    ));
    assert!(worst <= 1e-3, "worst Hall round-trip displacement {worst}");
    assert!(
        failures.is_empty(),
        "{} Hall asymmetric units differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn change_setting_preserves_group_volume_and_atoms() {
    let repository = root();
    let cases = [
        ("tests/materials/diamond.cif", 526),
        ("tests/materials/al2o3.cif", 461),
        ("tests/materials/anatase.cif", 427),
        ("tests/materials/catio3.cif", 293),
        ("tests/materials/paracetamol.cif", 82),
    ];
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for (file, target) in cases {
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let standardized = standardize(
            &structure,
            SymmetryOptions {
                symprec: 1e-3,
                ..SymmetryOptions::default()
            },
        )
        .unwrap();
        let changed = change_setting(&standardized.structure, target)
            .unwrap_or_else(|error| panic!("{file} target {target}: {error}"));
        let changed_dataset = detect_symmetry(
            &changed.structure,
            SymmetryOptions {
                symprec: 1e-3,
                setting: SettingChoice::HallNumber(target),
                ..SymmetryOptions::default()
            },
        )
        .unwrap();
        let options = SymmetryOptions {
            symprec: 1e-3,
            ..SymmetryOptions::default()
        };
        let original_primitive =
            xtalforge_symmetry::primitive_cell(&standardized.structure, options)
                .unwrap()
                .structure;
        let changed_primitive = xtalforge_symmetry::primitive_cell(&changed.structure, options)
            .unwrap()
            .structure;
        let volume_error =
            (changed_primitive.lattice().volume() - original_primitive.lattice().volume()).abs()
                / original_primitive.lattice().volume();
        let atoms_ok =
            changed_primitive.p1().unwrap().n_atoms() == original_primitive.p1().unwrap().n_atoms();
        if changed_dataset.hall_number != target
            || changed_dataset.number != standardized.dataset.number
            || volume_error > 1e-6
            || !atoms_ok
        {
            worst = 1.0;
            failures.push(format!(
                "{file}: changed Hall {} number {} volume {volume_error:.3e} atoms {atoms_ok}",
                changed_dataset.hall_number, changed_dataset.number
            ));
        }
    }
    assert!(worst <= 0.5, "at least one setting change differs");
    assert!(
        failures.is_empty(),
        "{} setting changes differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn set_space_group_imposes_and_reinterprets() {
    let repository = root();
    let text = std::fs::read_to_string(repository.join("tests/materials/nacl.cif")).unwrap();
    let structure = read_cif(&text).unwrap();
    let group = SpaceGroup::from_number(225).unwrap();
    for mode in [SetMode::Reinterpret, SetMode::Impose] {
        let report = set_space_group(&structure, &group, mode).unwrap();
        let dataset = detect_symmetry(
            &report.structure,
            SymmetryOptions {
                symprec: 1e-3,
                ..SymmetryOptions::default()
            },
        )
        .unwrap();
        assert_eq!(dataset.number, 225);
    }
}
