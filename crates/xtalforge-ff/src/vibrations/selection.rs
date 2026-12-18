//! IR and Raman selection rules from the molecular point group (Task 24.10.9).
//!
//! A mode is IR-active when its displacement contains the vector
//! representation and Raman-active when it contains the symmetric rank-2
//! representation.  The projection operators are evaluated numerically from
//! the point-group operations, so no character table is stored:
//!
//! ```text
//! P_dipole = 1/|G| sum_g chi_vec(g) R_g
//! P_raman  = 1/|G| sum_g chi_sym(g) R_g
//! ```
//!
//! with `chi_vec(g) = tr R_g` and
//! `chi_sym(g) = (chi_vec(g)^2 + chi_vec(g^2)) / 2`.  Zero and imaginary modes
//! are not classified.  Linear molecules have infinite point groups and are
//! rejected when the finite operation list is requested.

use serde::{Deserialize, Serialize};
use xtalforge_core::Structure;
use xtalforge_symmetry::molecular_point_group_with_operations;

use crate::Error;

use super::modes::VibrationalModes;

/// IR and Raman activity of one mode.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct ModeActivity {
    /// Mode index in the source [`VibrationalModes`].
    pub mode: usize,
    /// Whether the mode is IR-active.
    pub ir: bool,
    /// Whether the mode is Raman-active.
    pub raman: bool,
}

/// Selection-rule summary for a molecule.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct SelectionRules {
    /// Schoenflies symbol of the detected point group.
    pub point_group: String,
    /// Group order, including improper operations.
    pub order: usize,
    /// Whether the group contains the inversion.
    pub has_inversion: bool,
    /// Activity of every non-zero, real mode.
    pub activities: Vec<ModeActivity>,
    /// Number of IR-active modes.
    pub ir_active: usize,
    /// Number of Raman-active modes.
    pub raman_active: usize,
    /// Whether the mutual-exclusion rule holds (all centrosymmetric modes).
    pub mutual_exclusion: bool,
}

/// Classifies the real modes of a molecule by their IR and Raman activity.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a non-positive tolerance, a mismatch
/// between the modes and the P1 atom count, or an invalid mode array. Returns
/// the point-group errors for linear or unsupported molecules.
pub fn selection_rules(
    structure: &Structure,
    modes: &VibrationalModes,
    tolerance: f64,
) -> Result<SelectionRules, Error> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(Error::InvalidInput(format!(
            "point-group tolerance must be positive, got {tolerance}"
        )));
    }
    let p1 = structure.p1()?;
    let points: Vec<(String, [f64; 3])> = p1
        .atoms
        .iter()
        .map(|atom| (atom.element.clone(), p1.lattice.to_cart(atom.frac)))
        .collect();
    let (group, operations) = molecular_point_group_with_operations(&points, tolerance)?;
    let atom_count = points.len();
    if modes.modes.iter().any(|mode| mode.len() != atom_count) {
        return Err(Error::InvalidInput(
            "the modes and the structure have different atom counts".to_owned(),
        ));
    }
    let order = operations.len() as f64;
    let mut activities = Vec::new();
    for (index, mode) in modes.modes.iter().enumerate() {
        if modes.zero_modes.contains(&index) || modes.imaginary.contains(&index) {
            continue;
        }
        let norm = mode
            .iter()
            .map(|vector| vector[0] * vector[0] + vector[1] * vector[1] + vector[2] * vector[2])
            .sum::<f64>()
            .sqrt();
        if norm <= 1e-12 {
            continue;
        }
        let mut dipole = vec![[0.0_f64; 3]; atom_count];
        let mut raman = vec![[0.0_f64; 3]; atom_count];
        for operation in &operations {
            let matrix = &operation.matrix;
            let [[m00, _, _], [_, m11, _], [_, _, m22]] = *matrix;
            let chi = m00 + m11 + m22;
            let square = multiply(matrix, matrix);
            let [[s00, _, _], [_, s11, _], [_, _, s22]] = square;
            let chi_square = s00 + s11 + s22;
            let chi_raman = 0.5 * (chi * chi + chi_square);
            let mut rotated = vec![[0.0_f64; 3]; atom_count];
            for (source, target) in operation.permutation.iter().enumerate() {
                if let (Some(slot), Some(vector)) = (rotated.get_mut(*target), mode.get(source)) {
                    *slot = apply(matrix, *vector);
                }
            }
            for ((dipole_atom, raman_atom), value) in
                dipole.iter_mut().zip(raman.iter_mut()).zip(rotated.iter())
            {
                let [x, y, z] = *value;
                for (slot, component) in dipole_atom.iter_mut().zip([x, y, z]) {
                    *slot += chi * component;
                }
                for (slot, component) in raman_atom.iter_mut().zip([x, y, z]) {
                    *slot += chi_raman * component;
                }
            }
        }
        let dipole_norm = vector_norm(&dipole) / order / norm;
        let raman_norm = vector_norm(&raman) / order / norm;
        activities.push(ModeActivity {
            mode: index,
            ir: dipole_norm > 1e-6,
            raman: raman_norm > 1e-6,
        });
    }
    let ir_active = activities.iter().filter(|activity| activity.ir).count();
    let raman_active = activities.iter().filter(|activity| activity.raman).count();
    let mutual_exclusion = group.has_inversion
        && activities
            .iter()
            .all(|activity| !(activity.ir && activity.raman));
    Ok(SelectionRules {
        point_group: group.schoenflies,
        order: group.order,
        has_inversion: group.has_inversion,
        activities,
        ir_active,
        raman_active,
        mutual_exclusion,
    })
}

fn multiply(left: &[[f64; 3]; 3], right: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let [[r00, r01, r02], [r10, r11, r12], [r20, r21, r22]] = *right;
    let columns = [[r00, r10, r20], [r01, r11, r21], [r02, r12, r22]];
    let [first, second, third] = columns;
    [apply(left, first), apply(left, second), apply(left, third)]
}

fn apply(matrix: &[[f64; 3]; 3], vector: [f64; 3]) -> [f64; 3] {
    let [[a, b, c], [d, e, f], [g, h, i]] = *matrix;
    let [x, y, z] = vector;
    [
        a * x + b * y + c * z,
        d * x + e * y + f * z,
        g * x + h * y + i * z,
    ]
}

fn vector_norm(values: &[[f64; 3]]) -> f64 {
    values
        .iter()
        .map(|vector| {
            let [x, y, z] = *vector;
            x * x + y * y + z * z
        })
        .sum::<f64>()
        .sqrt()
}
