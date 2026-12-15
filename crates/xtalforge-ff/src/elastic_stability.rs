#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed-size numeric kernels

//! Born stability criteria and universal anisotropy for elastic tensors.

use serde::{Deserialize, Serialize};

use xtalforge_core::Error;

/// One Born stability inequality.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BornCriterion {
    /// Criterion name in Voigt notation.
    pub name: String,
    /// Evaluated left-hand side; it must be positive.
    pub value: f64,
    /// Whether the inequality holds.
    pub satisfied: bool,
}

/// Mechanical stability report for one Laue class.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BornStability {
    /// Lattice system whose criteria were evaluated.
    pub lattice_system: String,
    /// True when every criterion is satisfied.
    pub stable: bool,
    /// Individual inequalities, in a stable order.
    pub criteria: Vec<BornCriterion>,
}

/// Universal anisotropy index A^U = 5 G_V/G_R + B_V/B_R - 6.
#[must_use]
pub(crate) fn universal_anisotropy_value(
    bulk_voigt: f64,
    bulk_reuss: f64,
    shear_voigt: f64,
    shear_reuss: f64,
) -> f64 {
    if bulk_reuss.abs() < 1e-12 || shear_reuss.abs() < 1e-12 {
        return 0.0;
    }
    5.0 * shear_voigt / shear_reuss + bulk_voigt / bulk_reuss - 6.0
}

/// Smallest Cholesky pivot of a 6x6 stiffness matrix.
pub(crate) fn cholesky_pivot(matrix: &[[f64; 6]; 6]) -> Option<f64> {
    let mut lower = [[0.0_f64; 6]; 6];
    let mut smallest = f64::INFINITY;
    for row in 0..6 {
        for column in 0..=row {
            let mut sum = matrix[row][column];
            for k in 0..column {
                sum -= lower[row][k] * lower[column][k];
            }
            if row == column {
                if sum <= 1e-12 {
                    return None;
                }
                let pivot = sum.sqrt();
                smallest = smallest.min(pivot);
                lower[row][column] = pivot;
            } else {
                let divisor = lower[column][column];
                if divisor.abs() < 1e-12 {
                    return None;
                }
                lower[row][column] = sum / divisor;
            }
        }
    }
    Some(smallest)
}

fn criterion(name: &str, value: f64) -> BornCriterion {
    BornCriterion {
        name: name.to_owned(),
        value,
        satisfied: value.is_finite() && value > 0.0,
    }
}

/// Born stability criteria for a lattice system or Laue class.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an unknown lattice system.
pub(crate) fn born_stability_for(
    stiffness: &[[f64; 6]; 6],
    lattice_system: &str,
) -> Result<BornStability, Error> {
    let system = lattice_system.trim().to_ascii_lowercase();
    let mut criteria = Vec::new();
    match system.as_str() {
        "cubic" => {
            let c11 = stiffness[0][0];
            let c12 = stiffness[0][1];
            let c44 = stiffness[3][3];
            criteria.push(criterion("C11 - C12", c11 - c12));
            criteria.push(criterion("C11 + 2 C12", c11 + 2.0 * c12));
            criteria.push(criterion("C44", c44));
        }
        "hexagonal" => {
            let c11 = stiffness[0][0];
            let c12 = stiffness[0][1];
            let c13 = stiffness[0][2];
            let c33 = stiffness[2][2];
            let c44 = stiffness[3][3];
            let c66 = stiffness[5][5];
            criteria.push(criterion("C11 - C12", c11 - c12));
            criteria.push(criterion("C11 + C12", c11 + c12));
            criteria.push(criterion(
                "C33 (C11 + C12) - 2 C13^2",
                c33 * (c11 + c12) - 2.0 * c13 * c13,
            ));
            criteria.push(criterion("C44", c44));
            criteria.push(criterion("C66", c66));
        }
        "tetragonal" => {
            let c11 = stiffness[0][0];
            let c12 = stiffness[0][1];
            let c13 = stiffness[0][2];
            let c33 = stiffness[2][2];
            let c44 = stiffness[3][3];
            let c66 = stiffness[5][5];
            criteria.push(criterion("C11 - C12", c11 - c12));
            criteria.push(criterion("C11 + C12", c11 + c12));
            criteria.push(criterion(
                "C33 (C11 + C12) - 2 C13^2",
                c33 * (c11 + c12) - 2.0 * c13 * c13,
            ));
            criteria.push(criterion("C44", c44));
            criteria.push(criterion("C66", c66));
        }
        "orthorhombic" => {
            let c11 = stiffness[0][0];
            let c12 = stiffness[0][1];
            let c13 = stiffness[0][2];
            let c22 = stiffness[1][1];
            let c23 = stiffness[1][2];
            let c33 = stiffness[2][2];
            let c44 = stiffness[3][3];
            let c55 = stiffness[4][4];
            let c66 = stiffness[5][5];
            criteria.push(criterion("C11", c11));
            criteria.push(criterion("C22", c22));
            criteria.push(criterion("C33", c33));
            criteria.push(criterion("C44", c44));
            criteria.push(criterion("C55", c55));
            criteria.push(criterion("C66", c66));
            criteria.push(criterion("C11 C22 - C12^2", c11 * c22 - c12 * c12));
            criteria.push(criterion("C11 C33 - C13^2", c11 * c33 - c13 * c13));
            criteria.push(criterion("C22 C33 - C23^2", c22 * c33 - c23 * c23));
            let determinant = c11 * c22 * c33 + 2.0 * c12 * c13 * c23
                - c11 * c23 * c23
                - c22 * c13 * c13
                - c33 * c12 * c12;
            criteria.push(criterion("det C_normal", determinant));
        }
        "monoclinic" | "triclinic" | "trigonal" => {
            let pivot = cholesky_pivot(stiffness);
            criteria.push(BornCriterion {
                name: "positive_definite".to_owned(),
                value: pivot.unwrap_or(0.0),
                satisfied: pivot.is_some(),
            });
        }
        other => {
            return Err(Error::InvalidInput(format!(
                "unknown lattice system {other:?}; use cubic, hexagonal, tetragonal, orthorhombic, monoclinic, trigonal or triclinic"
            )));
        }
    }
    let stable = criteria.iter().all(|item| item.satisfied);
    Ok(BornStability {
        lattice_system: system,
        stable,
        criteria,
    })
}
