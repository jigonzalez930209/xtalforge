//! Property-based invariants from Task 24.14.3 for format round trips.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_io::registry::FORMATS;
use xtalforge_io::{read_structure, write_structure};
use xtalforge_testkit::strategies::{AtomSpec, LatticeSpec, StructureSpec};
use xtalforge_testkit::structure::{
    PeriodicAtom, PeriodicStructure, StructureTolerance, compare_structures,
};

fn moderate_lattice() -> impl Strategy<Value = LatticeSpec> {
    (
        4.0_f64..12.0,
        4.0_f64..12.0,
        4.0_f64..12.0,
        60.0_f64..120.0,
        60.0_f64..120.0,
        60.0_f64..120.0,
    )
        .prop_filter("non-degenerate cell", |(_, _, _, alpha, beta, gamma)| {
            let (ca, cb, cg) = (
                alpha.to_radians().cos(),
                beta.to_radians().cos(),
                gamma.to_radians().cos(),
            );
            1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg > 0.2
        })
        .prop_map(|(a, b, c, alpha, beta, gamma)| LatticeSpec {
            parameters: [a, b, c, alpha, beta, gamma],
        })
}

fn moderate_structure() -> impl Strategy<Value = StructureSpec> {
    (
        moderate_lattice(),
        proptest::collection::vec(
            (
                proptest::sample::select(vec!["Si", "O", "Na", "Cl", "Fe", "C"]),
                [0.02_f64..0.98, 0.02_f64..0.98, 0.02_f64..0.98],
            ),
            1..7,
        ),
    )
        .prop_map(|(lattice, atoms)| StructureSpec {
            lattice,
            atoms: atoms
                .into_iter()
                .map(|(element, frac)| AtomSpec {
                    element: element.to_owned(),
                    frac,
                })
                .collect(),
        })
}

fn structure(spec: &StructureSpec) -> Structure {
    let lattice = Lattice::new(spec.lattice.matrix()).unwrap();
    let mut builder = StructureBuilder::new("generated", lattice);
    for (index, atom) in spec.atoms.iter().enumerate() {
        builder = builder.site(
            Site::new(
                format!("{}@{}", atom.element, index),
                &atom.element,
                atom.frac,
            )
            .unwrap(),
        );
    }
    builder.build().unwrap()
}

fn periodic(structure: &Structure) -> PeriodicStructure {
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

fn tolerance(format: &str) -> StructureTolerance {
    match format {
        "cssr" => StructureTolerance {
            lattice: 5e-4,
            position: 2e-3,
        },
        "pdb" => StructureTolerance {
            lattice: 2e-3,
            position: 5e-3,
        },
        "shelx" => StructureTolerance {
            lattice: 1e-3,
            position: 2e-3,
        },
        _ => StructureTolerance {
            lattice: 1e-4,
            position: 1e-3,
        },
    }
}

#[test]
fn writable_cell_formats_cover_the_expected_list() {
    let formats = FORMATS
        .iter()
        .filter(|format| {
            format.name != "optimade"
                && format.read.is_some()
                && format.write.is_some()
                && format.capabilities.cell
        })
        .map(|format| format.name)
        .collect::<Vec<_>>();
    for expected in [
        "cif",
        "mcif",
        "poscar",
        "pmg-json",
        "cssr",
        "gen",
        "lammps-data",
        "shelx",
        "pdb",
        "xyz",
        "extxyz",
        "pwscf",
        "castep",
        "fhi-aims",
        "cp2k",
        "abinit",
        "crystal",
    ] {
        assert!(formats.contains(&expected), "missing format {expected}");
    }
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(12))]

    #[test]
    fn write_then_read_is_the_identity_for_every_cell_format(spec in moderate_structure()) {
        let original = structure(&spec);
        for format in FORMATS
            .iter()
            .filter(|format| {
                format.name != "optimade"
                    && format.read.is_some()
                    && format.write.is_some()
                    && format.capabilities.cell
            })
        {
            let written = write_structure(&original, format.name).unwrap();
            let read_back = read_structure(&written, format.name).unwrap();
            let tolerance = tolerance(format.name);
            let comparison = compare_structures(
                &periodic(&original),
                &periodic(&read_back),
                &tolerance,
            );
            prop_assert!(
                comparison.is_ok(),
                "{} round trip differed: {:?}",
                format.name,
                comparison.err()
            );
        }
    }
}
