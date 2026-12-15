//! Property-based invariants from Task 24.14.3, exercised through the
//! strategies of Task 24.0.9.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use xtalforge_core::{Lattice, P1Cell, Site, StructureBuilder, SymOp};

use xtalforge_testkit::strategies::{AtomSpec, LatticeSpec, StructureSpec};

fn moderate_lattice() -> impl Strategy<Value = LatticeSpec> {
    (
        3.0_f64..12.0,
        3.0_f64..12.0,
        3.0_f64..12.0,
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
                [0.0_f64..1.0, 0.0_f64..1.0, 0.0_f64..1.0],
            ),
            1..10,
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

fn lattice_scale(matrix: [[f64; 3]; 3]) -> f64 {
    matrix
        .iter()
        .flatten()
        .map(|value| value.abs())
        .fold(1.0_f64, f64::max)
}

fn p1_lattice_close(left: &P1Cell, right: &P1Cell) -> bool {
    let scale = lattice_scale(left.lattice.matrix()).max(lattice_scale(right.lattice.matrix()));
    left.lattice
        .matrix()
        .iter()
        .flatten()
        .zip(right.lattice.matrix().iter().flatten())
        .all(|(a, b)| (a - b).abs() <= 1e-7 * scale)
}

fn p1_atoms_close(left: &P1Cell, right: &P1Cell) -> bool {
    if left.atoms.len() != right.atoms.len() {
        return false;
    }
    let key = |atom: &xtalforge_core::P1Atom| {
        (
            atom.element.clone(),
            (atom.frac[0].rem_euclid(1.0) * 1e9).round() as i64,
            (atom.frac[1].rem_euclid(1.0) * 1e9).round() as i64,
            (atom.frac[2].rem_euclid(1.0) * 1e9).round() as i64,
        )
    };
    let mut actual = left.atoms.clone();
    let mut expected = right.atoms.clone();
    actual.sort_by_key(key);
    expected.sort_by_key(key);
    actual.iter().zip(&expected).all(|(a, b)| {
        a.element == b.element
            && (0..3).all(|axis| {
                let mut difference =
                    (a.frac[axis].rem_euclid(1.0) - b.frac[axis].rem_euclid(1.0)).rem_euclid(1.0);
                if difference > 0.5 {
                    difference -= 1.0;
                }
                difference.abs() <= 1e-7
            })
    })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(32))]

    #[test]
    fn a_diagonal_supercell_replicates_every_p1_atom(spec in moderate_structure()) {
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

    #[test]
    fn p1_expansion_commutes_with_supercells(
        spec in moderate_structure(),
        repeats in (1u32..=2, 1u32..=2, 1u32..=2),
    ) {
        let lattice = Lattice::new(spec.lattice.matrix()).unwrap();
        let inversion = SymOp::new(
            [[-1, 0, 0], [0, -1, 0], [0, 0, -1]],
            [0.0, 0.0, 0.0],
        )
        .unwrap();
        let mut builder = StructureBuilder::new("generated", lattice)
            .hall("P -1")
            .operation(SymOp::identity())
            .operation(inversion);
        for (index, atom) in spec.atoms.iter().enumerate() {
            builder = builder.site(
                Site::new(format!("{}@{index}", atom.element), &atom.element, atom.frac).unwrap(),
            );
        }
        let structure = builder.build().unwrap();
        let (na, nb, nc) = repeats;
        let direct = structure.supercell(na, nb, nc).unwrap().p1().unwrap();
        let expanded = structure.as_p1().unwrap();
        let via_p1 = expanded.supercell(na, nb, nc).unwrap().p1().unwrap();
        prop_assert!(p1_lattice_close(&direct, &via_p1));
        prop_assert!(p1_atoms_close(&direct, &via_p1));
    }

    #[test]
    fn minimum_image_is_no_larger_than_any_image(
        spec in moderate_lattice(),
        delta in proptest::array::uniform3(-2.0_f64..2.0),
    ) {
        let lattice = Lattice::new(spec.matrix()).unwrap();
        let (shift, distance) = lattice.minimum_image(delta);
        for axis in 0..3 {
            let residual = delta[axis] - shift[axis];
            prop_assert!((residual - residual.round()).abs() <= 1e-9);
        }
        let cart = lattice.to_cart(shift);
        let norm = (cart[0] * cart[0] + cart[1] * cart[1] + cart[2] * cart[2]).sqrt();
        prop_assert!((norm - distance).abs() <= 1e-9);
        for i in -3..=3 {
            for j in -3..=3 {
                for k in -3..=3 {
                    let candidate = lattice.to_cart([
                        delta[0] - i as f64,
                        delta[1] - j as f64,
                        delta[2] - k as f64,
                    ]);
                    let candidate_distance =
                        (candidate[0] * candidate[0] + candidate[1] * candidate[1] + candidate[2] * candidate[2])
                            .sqrt();
                    prop_assert!(
                        distance <= candidate_distance + 1e-9,
                        "minimum {distance} exceeds image [{i},{j},{k}] at {candidate_distance}"
                    );
                }
            }
        }
    }
}
