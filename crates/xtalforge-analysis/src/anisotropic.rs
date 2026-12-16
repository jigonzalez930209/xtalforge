//! Anisotropic Debye-Waller tensors in the CIF convention.
//!
//! The CIF `_atom_site_aniso_U_ij` values are contracted with reciprocal cell
//! lengths, `T = exp(-2 pi^2 sum_ij U_ij h_i h_j a*_i a*_j)`, where `a*_i`
//! are the lengths of the reciprocal basis vectors. The dimensionless tensor
//! `U*_ij = a*_i a*_j U_ij` makes the symmetry action transparent: each site
//! tensor is first averaged over its site-symmetry operations and then
//! rotated by `R U* R^T` with the direct fractional rotation `R` of the
//! operation that generated the image, matching the cctbx convention.

use std::f64::consts::PI;

use xtalforge_core::{Error, Lattice, Site, Structure, SymOp};

/// A symmetric tensor in the dimensionless reciprocal frame.
pub(super) type Tensor = [[f64; 3]; 3];

/// Distance tolerance for site-symmetry operations, matching `Structure::p1`.
const SITE_SYMMETRY_TOLERANCE: f64 = 0.05;

/// Lengths of the reciprocal basis vectors `a*, b*, c*`.
///
/// # Errors
///
/// Returns the error of [`Lattice::reciprocal`].
pub(super) fn reciprocal_lengths(lattice: &Lattice) -> Result<[f64; 3], Error> {
    let rows = lattice.reciprocal(false)?.matrix();
    Ok(rows.map(|[x, y, z]| (x * x + y * y + z * z).sqrt()))
}

fn cif_to_star(u: [f64; 6], lengths: [f64; 3]) -> Tensor {
    let [u11, u22, u33, u12, u13, u23] = u;
    let [a, b, c] = lengths;
    [
        [u11 * a * a, u12 * a * b, u13 * a * c],
        [u12 * a * b, u22 * b * b, u23 * b * c],
        [u13 * a * c, u23 * b * c, u33 * c * c],
    ]
}

fn add(left: Tensor, right: Tensor) -> Tensor {
    let [l0, l1, l2] = left;
    let [r0, r1, r2] = right;
    let add_row = |[a0, a1, a2]: [f64; 3], [b0, b1, b2]: [f64; 3]| [a0 + b0, a1 + b1, a2 + b2];
    [add_row(l0, r0), add_row(l1, r1), add_row(l2, r2)]
}

fn scale(tensor: Tensor, factor: f64) -> Tensor {
    tensor.map(|row| row.map(|value| value * factor))
}

/// `R * tensor * R^T` for an integer direct-space rotation.
pub(super) fn rotate(tensor: Tensor, rotation: [[i32; 3]; 3]) -> Tensor {
    let [[r00, r01, r02], [r10, r11, r12], [r20, r21, r22]] =
        rotation.map(|row| row.map(f64::from));
    let [[t00, t01, t02], [t10, t11, t12], [t20, t21, t22]] = tensor;
    let m00 = r00 * t00 + r01 * t10 + r02 * t20;
    let m01 = r00 * t01 + r01 * t11 + r02 * t21;
    let m02 = r00 * t02 + r01 * t12 + r02 * t22;
    let m10 = r10 * t00 + r11 * t10 + r12 * t20;
    let m11 = r10 * t01 + r11 * t11 + r12 * t21;
    let m12 = r10 * t02 + r11 * t12 + r12 * t22;
    let m20 = r20 * t00 + r21 * t10 + r22 * t20;
    let m21 = r20 * t01 + r21 * t11 + r22 * t21;
    let m22 = r20 * t02 + r21 * t12 + r22 * t22;
    [
        [
            m00 * r00 + m01 * r01 + m02 * r02,
            m00 * r10 + m01 * r11 + m02 * r12,
            m00 * r20 + m01 * r21 + m02 * r22,
        ],
        [
            m10 * r00 + m11 * r01 + m12 * r02,
            m10 * r10 + m11 * r11 + m12 * r12,
            m10 * r20 + m11 * r21 + m12 * r22,
        ],
        [
            m20 * r00 + m21 * r01 + m22 * r02,
            m20 * r10 + m21 * r11 + m22 * r12,
            m20 * r20 + m21 * r21 + m22 * r22,
        ],
    ]
}

/// Projects every site tensor onto its site-symmetry group.
pub(super) fn projected_site_tensors(
    structure: &Structure,
    operations: &[SymOp],
    lengths: [f64; 3],
) -> Vec<Option<Tensor>> {
    structure
        .sites()
        .iter()
        .map(|site: &Site| {
            let base = cif_to_star(site.u_aniso()?, lengths);
            let mut sum = [[0.0; 3]; 3];
            let mut count = 0usize;
            for operation in operations {
                let mapped = operation.apply(site.frac());
                if structure.lattice().distance(site.frac(), mapped) <= SITE_SYMMETRY_TOLERANCE {
                    sum = add(sum, rotate(base, operation.rotation()));
                    count += 1;
                }
            }
            Some(if count == 0 {
                base
            } else {
                scale(sum, 1.0 / count as f64)
            })
        })
        .collect()
}

/// `2 pi^2 h^T U* h` for one reflection.
pub(super) fn exponent(tensor: &Tensor, hkl: [i32; 3]) -> f64 {
    let [[u00, u01, u02], [_, u11, u12], [_, _, u22]] = *tensor;
    let [h, k, l] = hkl.map(f64::from);
    let sum =
        h * h * u00 + k * k * u11 + l * l * u22 + 2.0 * (h * k * u01 + h * l * u02 + k * l * u12);
    2.0 * PI * PI * sum
}
