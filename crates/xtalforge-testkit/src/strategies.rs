//! Property-test strategies for lattices, structures and operations
//! (Task 24.0.9).
//!
//! The strategies generate plain data so a crate can use them without making
//! the testkit depend on `xtalforge-core` (which would create a dependency
//! cycle through the test dev-dependency).

use proptest::collection::vec;
use proptest::prelude::*;

/// A cell generated from six parameters in the valid range.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LatticeSpec {
    /// `(a, b, c, alpha, beta, gamma)` in Angstrom and degrees.
    pub parameters: [f64; 6],
}

impl LatticeSpec {
    /// Cell matrix rows derived from the parameters.
    #[must_use]
    pub fn matrix(&self) -> [[f64; 3]; 3] {
        let [a, b, c, alpha, beta, gamma] = self.parameters;
        let (sin_gamma, cos_gamma) = gamma.to_radians().sin_cos();
        let (_sin_beta, cos_beta) = beta.to_radians().sin_cos();
        let (_sin_alpha, cos_alpha) = alpha.to_radians().sin_cos();
        let volume_factor =
            (1.0 - cos_alpha * cos_alpha - cos_beta * cos_beta - cos_gamma * cos_gamma
                + 2.0 * cos_alpha * cos_beta * cos_gamma)
                .max(1e-6)
                .sqrt();
        [
            [a, 0.0, 0.0],
            [b * cos_gamma, b * sin_gamma, 0.0],
            [
                c * cos_beta,
                c * (cos_alpha - cos_beta * cos_gamma) / sin_gamma.max(1e-6),
                c * volume_factor / sin_gamma.max(1e-6),
            ],
        ]
    }
}

/// An atom in a generated structure.
#[derive(Debug, Clone, PartialEq)]
pub struct AtomSpec {
    /// Element symbol from a small set.
    pub element: String,
    /// Fractional coordinates in `[0, 1)`.
    pub frac: [f64; 3],
}

/// A generated periodic structure.
#[derive(Debug, Clone, PartialEq)]
pub struct StructureSpec {
    /// Cell parameters.
    pub lattice: LatticeSpec,
    /// Atoms, at least one.
    pub atoms: Vec<AtomSpec>,
}

fn fraction() -> impl Strategy<Value = f64> {
    (0.0_f64..1.0).prop_map(|value| value)
}

fn element() -> impl Strategy<Value = String> {
    prop::sample::select(vec!["Si", "O", "Na", "Cl", "Fe", "C"]).prop_map(str::to_owned)
}

/// Lattices with moderate and near-degenerate skew.
pub fn arb_lattice() -> impl Strategy<Value = LatticeSpec> {
    (
        2.0_f64..20.0,
        2.0_f64..20.0,
        2.0_f64..20.0,
        30.0_f64..150.0,
        30.0_f64..150.0,
        30.0_f64..150.0,
    )
        .prop_map(|(a, b, c, alpha, beta, gamma)| LatticeSpec {
            parameters: [a, b, c, alpha, beta, gamma],
        })
}

/// Structures with one to twenty atoms.
pub fn arb_structure() -> impl Strategy<Value = StructureSpec> {
    (
        arb_lattice(),
        vec((element(), [fraction(), fraction(), fraction()]), 1..20),
    )
        .prop_map(|(lattice, atoms)| StructureSpec {
            lattice,
            atoms: atoms
                .into_iter()
                .map(|(element, frac)| AtomSpec { element, frac })
                .collect(),
        })
}

/// Integer rotations with determinant `+1` or `-1` and a translation in
/// `[0, 1)`.
pub fn arb_symmetry_operation() -> impl Strategy<Value = ([[i32; 3]; 3], [f64; 3])> {
    (
        proptest::array::uniform3(proptest::array::uniform3(-1i32..=1)),
        [fraction(), fraction(), fraction()],
    )
        .prop_filter("unimodular rotation", |(rotation, _)| {
            let det = determinant(*rotation);
            det == 1 || det == -1
        })
}

fn determinant(matrix: [[i32; 3]; 3]) -> i32 {
    matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
}
