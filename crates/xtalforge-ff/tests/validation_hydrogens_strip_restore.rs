//! Hydrogen strip-restore on MOFs and molecular crystals (Task 24.7.16).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_build::{HydrogenOptions, add_hydrogens};
use xtalforge_core::{Site, Structure, StructureBuilder};
use xtalforge_ff::{OptimizeOptions, RelaxMode, UffCalculator, fire};
use xtalforge_io::{read_cif, read_sdf};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let root = repository();
    let reference =
        ReferenceFile::load(root.join("tests/reference/materials/hydrogens_strip_restore.json"))
            .unwrap();
    reference.verify_inputs(&root).unwrap();
    reference
}

fn strip_hydrogens(structure: &Structure) -> (Structure, Vec<usize>) {
    let mut map = vec![usize::MAX; structure.sites().len()];
    let mut builder = StructureBuilder::new(structure.name(), *structure.lattice())
        .hall(structure.hall().to_owned());
    for operation in structure.operations() {
        builder = builder.operation(*operation);
    }
    for (key, value) in structure.metadata() {
        builder = builder.metadata(key.clone(), value.clone());
    }
    let mut heavy = Vec::new();
    for (index, site) in structure.sites().iter().enumerate() {
        if site.element() == "H" {
            continue;
        }
        map[index] = heavy.len();
        heavy.push(index);
        builder = builder.site(site.clone());
    }
    for bond in structure.explicit_bonds() {
        let first = map[bond.i];
        let second = map[bond.j];
        if first == usize::MAX || second == usize::MAX {
            continue;
        }
        let mut shifted = *bond;
        shifted.i = first;
        shifted.j = second;
        builder = builder.explicit_bond(shifted);
    }
    for bond in structure.topology_bonds() {
        let first = map[bond.i];
        let second = map[bond.j];
        if first == usize::MAX || second == usize::MAX {
            continue;
        }
        let mut shifted = *bond;
        shifted.i = first;
        shifted.j = second;
        builder = builder.topology_bond(shifted);
    }
    (builder.build().unwrap(), heavy)
}

fn count_hydrogens(structure: &Structure) -> usize {
    structure
        .sites()
        .iter()
        .filter(|site| site.element() == "H")
        .count()
}

fn hydrogen_positions(structure: &Structure) -> Vec<[f64; 3]> {
    structure
        .sites()
        .iter()
        .filter(|site| site.element() == "H")
        .map(Site::frac)
        .collect()
}

fn relax(calculator: &UffCalculator, structure: &Structure, heavy: &[usize]) -> Structure {
    fire(
        calculator,
        structure,
        &OptimizeOptions {
            max_steps: 1000,
            force_tolerance: 0.02,
            energy_tolerance: 1e-10,
            cell: false,
            fixed_atoms: heavy.to_vec(),
            mode: RelaxMode::P1,
            max_step: 0.1,
            ..OptimizeOptions::default()
        },
    )
    .unwrap()
    .structure
}

fn max_hydrogen_error(first: &Structure, second: &Structure) -> f64 {
    let lattice = first.lattice();
    let reference = hydrogen_positions(second);
    let mut worst = 0.0_f64;
    for position in hydrogen_positions(first) {
        let nearest = reference
            .iter()
            .map(|candidate| lattice.distance(position, *candidate))
            .fold(f64::INFINITY, f64::min);
        worst = worst.max(nearest);
    }
    worst
}

#[test]
fn strip_restore_counts_and_geometry_match_reference() {
    let reference = fixture();
    let position_tolerance = reference.tolerance("position_angstrom").unwrap();
    let calculator = UffCalculator::with_defaults().unwrap();
    let mut worst_position = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let expected = case["hydrogen_count"].as_u64().unwrap() as usize;
        let (original, periodic) = if case["kind"] == "molecule" {
            let original = read_sdf(case["sdf"].as_str().unwrap()).unwrap();
            (original, false)
        } else {
            let text =
                std::fs::read_to_string(repository().join(case["file"].as_str().unwrap())).unwrap();
            (read_cif(&text).unwrap(), true)
        };
        let (heavy, heavy_indices) = strip_hydrogens(&original);
        assert_eq!(
            heavy.sites().len(),
            case["heavy_count"].as_u64().unwrap() as usize
        );
        assert_eq!(count_hydrogens(&original), expected, "{name}: source count");
        let restored = add_hydrogens(&heavy, &HydrogenOptions::default()).unwrap();
        assert_eq!(
            count_hydrogens(&restored),
            expected,
            "{name}: restored count"
        );
        let error = if periodic {
            let relaxed_original = relax(&calculator, &original, &heavy_indices);
            let relaxed_restored = relax(
                &calculator,
                &restored,
                &(0..heavy.sites().len()).collect::<Vec<_>>(),
            );
            max_hydrogen_error(&relaxed_original, &relaxed_restored)
        } else {
            max_hydrogen_error(&original, &restored)
        };
        worst_position = worst_position.max(error);
        assert!(
            error <= position_tolerance,
            "{name}: hydrogen position error {error}"
        );
    }
    let _ = record(Measurement::new(
        "add_hydrogens",
        "MOFs and molecular crystals strip-restore",
        "L2",
        "corpus CIFs and RDKit 2026.9.3",
        "max_hydrogen_position_error_angstrom",
        worst_position,
        position_tolerance,
    ));
}
