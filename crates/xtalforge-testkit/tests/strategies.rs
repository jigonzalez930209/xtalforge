//! Property tests for the generated lattices (Task 24.0.9).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use xtalforge_testkit::strategies::{arb_lattice, arb_structure, arb_symmetry_operation};

proptest! {
    #![proptest_config(ProptestConfig::with_cases(256))]

    #[test]
    fn generated_lattices_are_nonsingular(spec in arb_lattice()) {
        let matrix = spec.matrix();
        let det = matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
            - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
            + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]);
        prop_assert!(det.abs() > 1e-6, "singular cell: {det}");
        for value in spec.parameters {
            prop_assert!(value.is_finite());
        }
    }

    #[test]
    fn generated_structures_have_atoms_and_finite_coordinates(spec in arb_structure()) {
        prop_assert!(!spec.atoms.is_empty());
        for atom in &spec.atoms {
            prop_assert!(!atom.element.is_empty());
            for value in atom.frac {
                prop_assert!((0.0..1.0).contains(&value));
            }
        }
    }

    #[test]
    fn generated_operations_are_unimodular(operation in arb_symmetry_operation()) {
        let (rotation, translation) = operation;
        let det = rotation[0][0] * (rotation[1][1] * rotation[2][2] - rotation[1][2] * rotation[2][1])
            - rotation[0][1] * (rotation[1][0] * rotation[2][2] - rotation[1][2] * rotation[2][0])
            + rotation[0][2] * (rotation[1][0] * rotation[2][1] - rotation[1][1] * rotation[2][0]);
        prop_assert!(det == 1 || det == -1);
        for value in translation {
            prop_assert!((0.0..1.0).contains(&value));
        }
    }
}
