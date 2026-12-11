//! Property-based invariants from Task 24.14.3, exercised through the
//! strategies of Task 24.0.9.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use xtalforge_core::{Lattice, Site, StructureBuilder};

use xtalforge_testkit::strategies::arb_structure;

proptest! {
    #![proptest_config(ProptestConfig::with_cases(64))]

    #[test]
    fn a_diagonal_supercell_replicates_every_p1_atom(spec in arb_structure()) {
        let lattice = Lattice::new(spec.lattice.matrix()).unwrap();
        let mut builder = StructureBuilder::new("generated", lattice);
        for (index, atom) in spec.atoms.iter().enumerate() {
            builder = builder.site(
                Site::new(format!("{}@{index}", atom.element), &atom.element, atom.frac).unwrap(),
            );
        }
        let structure = builder.build().unwrap();
        let p1 = structure.p1().unwrap();
        let supercell = structure.supercell(2, 1, 2).unwrap().p1().unwrap();
        prop_assert_eq!(supercell.n_atoms(), p1.n_atoms() * 4);
        let mut expected = Vec::new();
        for atom in &p1.atoms {
            for i in 0..2 {
                for k in 0..2 {
                    expected.push([
                        (atom.frac[0] + f64::from(i)) / 2.0,
                        atom.frac[1],
                        (atom.frac[2] + f64::from(k)) / 2.0,
                    ]);
                }
            }
        }
        let mut actual = supercell
            .atoms
            .iter()
            .map(|atom| atom.frac)
            .collect::<Vec<_>>();
        for value in &mut actual {
            for component in value.iter_mut() {
                *component -= component.floor();
            }
        }
        for value in &mut expected {
            for component in value.iter_mut() {
                *component -= component.floor();
            }
        }
        let key = |value: &[f64; 3]| {
            (
                (value[0] * 1e9).round() as i64,
                (value[1] * 1e9).round() as i64,
                (value[2] * 1e9).round() as i64,
            )
        };
        actual.sort_by_key(key);
        expected.sort_by_key(key);
        prop_assert_eq!(actual.len(), expected.len());
        for (left, right) in actual.iter().zip(&expected) {
            for axis in 0..3 {
                let difference = (left[axis] - right[axis]).abs();
                prop_assert!(difference < 1e-7, "{left:?} vs {right:?}");
            }
        }
    }
}
