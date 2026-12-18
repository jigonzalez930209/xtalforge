#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed-size numeric kernels

//! Elastic tensor from stress finite differences (Task 9.6.1).
//!
//! Six Voigt engineering strain components are applied with a central
//! difference, the analytic stress of any [`Calculator`] is read, and the 6x6
//! stiffness is symmetrized and inverted to Voigt-Reuss-Hill moduli. Cubic,
//! hexagonal and tetragonal crystals use the symmetry-reduced strain set and
//! reconstruct the full matrix from the independent constants. An optional
//! inner-coordinate relaxation at each strained cell gives the relaxed-ion
//! tensor; the clamped-ion path keeps the fractional coordinates fixed.
//!
//! The Voigt convention is `(xx, yy, zz, yz, xz, xy)` with engineering shear
//! strains `gamma = 2 epsilon`; stress entries are Cauchy stress in GPa.

use serde::{Deserialize, Serialize};

use xtalforge_core::{Error, Structure, voigt_to_tensor};

use crate::elastic_stability::{BornStability, born_stability_for, universal_anisotropy_value};
use crate::elastic_strain::{detect_scheme, symmetry_reduced_deformation_set};
use crate::{Calculator, Error as FfError, Minimizer, OptimizeOptions};

/// Options for [`elastic_tensor`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElasticOptions {
    /// Magnitude of the applied engineering strain.
    pub strain: f64,
}

impl Default for ElasticOptions {
    fn default() -> Self {
        Self { strain: 0.005 }
    }
}

/// Options for [`elastic_tensor_with_options`].
#[derive(Debug, Clone, PartialEq)]
pub struct ElasticTensorOptions {
    /// Magnitude of the applied engineering strain.
    pub strain: f64,
    /// Whether the internal coordinates relax at each strained cell.
    pub relax_ions: bool,
    /// Whether to use the symmetry-reduced strain probe set.
    pub symmetry_reduce: bool,
    /// Force tolerance of the internal relaxation in eV/Angstrom.
    pub force_tolerance: f64,
    /// Maximum optimizer steps for each internal relaxation.
    pub max_steps: usize,
}

impl Default for ElasticTensorOptions {
    fn default() -> Self {
        Self {
            strain: 0.005,
            relax_ions: false,
            symmetry_reduce: true,
            force_tolerance: 1e-3,
            max_steps: 200,
        }
    }
}

/// Elastic tensor and derived moduli.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ElasticTensor {
    /// Stiffness matrix in GPa, Voigt notation.
    pub stiffness: [[f64; 6]; 6],
    /// Compliance matrix in 1/GPa.
    pub compliance: [[f64; 6]; 6],
    /// Voigt bulk modulus in GPa.
    pub bulk_modulus_voigt: f64,
    /// Reuss bulk modulus in GPa.
    pub bulk_modulus_reuss: f64,
    /// Hill bulk modulus in GPa.
    pub bulk_modulus_hill: f64,
    /// Voigt shear modulus in GPa.
    pub shear_modulus_voigt: f64,
    /// Reuss shear modulus in GPa.
    pub shear_modulus_reuss: f64,
    /// Hill shear modulus in GPa.
    pub shear_modulus_hill: f64,
    /// Hill Young modulus in GPa.
    pub young_modulus: f64,
    /// Hill Poisson ratio.
    pub poisson_ratio: f64,
    /// Universal anisotropy index `5 G_V/G_R + B_V/B_R - 6`.
    pub universal_anisotropy: f64,
    /// Born stability report; generic positive definiteness until a lattice
    /// system is supplied from a structure or by calling
    /// [`ElasticTensor::born_stability_for`].
    pub born_stability: BornStability,
    /// Whether the stiffness matrix is positive definite.
    pub stable: bool,
    /// Number of stress evaluations.
    pub evaluations: usize,
}

impl ElasticTensor {
    /// Builds the tensor and its derived moduli from a stiffness matrix.
    ///
    /// Without a crystal structure the Born report uses the triclinic
    /// positive-definiteness criterion.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidInput`] when the matrix is singular or not
    /// finite.
    pub fn from_stiffness(stiffness: [[f64; 6]; 6]) -> Result<Self, Error> {
        if !stiffness.iter().flatten().all(|value| value.is_finite()) {
            return Err(Error::InvalidInput(
                "the stiffness matrix must be finite".to_owned(),
            ));
        }
        let Some(compliance) = inverse6(stiffness) else {
            return Err(Error::InvalidInput(
                "the stiffness matrix is singular".to_owned(),
            ));
        };
        let bulk_voigt = (stiffness[0][0]
            + stiffness[1][1]
            + stiffness[2][2]
            + 2.0 * (stiffness[0][1] + stiffness[0][2] + stiffness[1][2]))
            / 9.0;
        let shear_voigt = (stiffness[0][0] + stiffness[1][1] + stiffness[2][2]
            - (stiffness[0][1] + stiffness[0][2] + stiffness[1][2])
            + 3.0 * (stiffness[3][3] + stiffness[4][4] + stiffness[5][5]))
            / 15.0;
        let bulk_reuss = 1.0
            / (compliance[0][0]
                + compliance[1][1]
                + compliance[2][2]
                + 2.0 * (compliance[0][1] + compliance[0][2] + compliance[1][2]));
        let shear_reuss = 15.0
            / (4.0 * (compliance[0][0] + compliance[1][1] + compliance[2][2])
                - 4.0 * (compliance[0][1] + compliance[0][2] + compliance[1][2])
                + 3.0 * (compliance[3][3] + compliance[4][4] + compliance[5][5]));
        let bulk_hill = 0.5 * (bulk_voigt + bulk_reuss);
        let shear_hill = 0.5 * (shear_voigt + shear_reuss);
        let young = if shear_hill.abs() > 1e-12 {
            9.0 * bulk_hill * shear_hill / (3.0 * bulk_hill + shear_hill)
        } else {
            0.0
        };
        let poisson = if bulk_hill.abs() > 1e-12 {
            (3.0 * bulk_hill - 2.0 * shear_hill) / (2.0 * (3.0 * bulk_hill + shear_hill))
        } else {
            0.0
        };
        let born_stability = born_stability_for(&stiffness, "triclinic")?;
        Ok(Self {
            stiffness,
            compliance,
            bulk_modulus_voigt: bulk_voigt,
            bulk_modulus_reuss: bulk_reuss,
            bulk_modulus_hill: bulk_hill,
            shear_modulus_voigt: shear_voigt,
            shear_modulus_reuss: shear_reuss,
            shear_modulus_hill: shear_hill,
            young_modulus: young,
            poisson_ratio: poisson,
            universal_anisotropy: universal_anisotropy_value(
                bulk_voigt,
                bulk_reuss,
                shear_voigt,
                shear_reuss,
            ),
            born_stability,
            stable: born_stability_for(&stiffness, "triclinic")?.stable,
            evaluations: 0,
        })
    }

    /// Born stability criteria evaluated for one lattice system.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidInput`] for an unknown lattice system.
    pub fn born_stability_for(&self, lattice_system: &str) -> Result<BornStability, Error> {
        born_stability_for(&self.stiffness, lattice_system)
    }

    /// Universal anisotropy index `A^U`.
    #[must_use]
    pub fn anisotropy_index(&self) -> f64 {
        self.universal_anisotropy
    }
}

/// Computes the elastic tensor with the legacy clamped-ion defaults.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a non-positive strain, a calculator
/// without stress, or a singular stiffness matrix, and the calculator errors.
pub fn elastic_tensor(
    structure: &Structure,
    calculator: &dyn Calculator,
    options: &ElasticOptions,
) -> Result<ElasticTensor, Error> {
    elastic_tensor_with_options(
        structure,
        calculator,
        &ElasticTensorOptions {
            strain: options.strain,
            ..ElasticTensorOptions::default()
        },
    )
}

/// Computes the elastic tensor with symmetry reduction and optional ion
/// relaxation.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for invalid strain or relaxation options,
/// a calculator without the needed stress or forces, or a singular stiffness
/// matrix, and the calculator errors.
pub fn elastic_tensor_with_options(
    structure: &Structure,
    calculator: &dyn Calculator,
    options: &ElasticTensorOptions,
) -> Result<ElasticTensor, Error> {
    if !options.strain.is_finite() || options.strain <= 0.0 {
        return Err(Error::InvalidInput(
            "the elastic strain must be positive and finite".to_owned(),
        ));
    }
    if options.relax_ions {
        if options.max_steps == 0 {
            return Err(Error::InvalidInput(
                "relaxed-ion elasticity needs at least one optimizer step".to_owned(),
            ));
        }
        if !options.force_tolerance.is_finite() || options.force_tolerance <= 0.0 {
            return Err(Error::InvalidInput(
                "the relaxation force tolerance must be positive and finite".to_owned(),
            ));
        }
        if !calculator.provides_forces() {
            return Err(Error::InvalidInput(format!(
                "calculator {} does not provide forces for ion relaxation",
                calculator.name()
            )));
        }
    }
    if !calculator.provides_stress() {
        return Err(Error::InvalidInput(format!(
            "calculator {} does not provide stress",
            calculator.name()
        )));
    }
    let (lattice_system, scheme) = detect_scheme(structure, options.symmetry_reduce);
    let mut columns = [[0.0_f64; 6]; 6];
    let mut evaluations = 0_usize;
    for &component in scheme.components() {
        let plus = stress_column(structure, calculator, options, component, options.strain)?;
        let minus = stress_column(structure, calculator, options, component, -options.strain)?;
        evaluations += 2;
        for row in 0..6 {
            columns[component][row] = (plus[row] - minus[row]) / (2.0 * options.strain);
        }
    }
    let stiffness = scheme.reconstruct(&columns)?;
    let mut tensor = ElasticTensor::from_stiffness(stiffness)?;
    tensor.evaluations = evaluations;
    tensor.born_stability = born_stability_for(&tensor.stiffness, &lattice_system)?;
    tensor.stable = tensor.born_stability.stable;
    Ok(tensor)
}

fn stress_column(
    structure: &Structure,
    calculator: &dyn Calculator,
    options: &ElasticTensorOptions,
    component: usize,
    strain_value: f64,
) -> Result<[f64; 6], Error> {
    let mut voigt = [0.0_f64; 6];
    voigt[component] = strain_value;
    let tensor = voigt_to_tensor(voigt)?;
    let mut deformed = xtalforge_core::strain(structure, tensor)?;
    if options.relax_ions {
        let relax_options = OptimizeOptions {
            max_steps: options.max_steps,
            force_tolerance: options.force_tolerance,
            energy_tolerance: 1e-10,
            cell: false,
            ..OptimizeOptions::default()
        };
        let relaxed =
            crate::optimize::minimize(calculator, &deformed, &relax_options, Minimizer::Lbfgs)
                .map_err(map_error)?;
        deformed = relaxed.structure;
    }
    let stress = calculator
        .stress(&deformed)
        .map_err(map_error)?
        .ok_or_else(|| {
            Error::InvalidInput(format!(
                "calculator {} returned no stress",
                calculator.name()
            ))
        })?;
    Ok(stress_voigt(stress))
}

/// Engineering strain tensors of the six Voigt deformations.
#[must_use]
pub fn deformation_set(strain: f64) -> Vec<[[f64; 3]; 3]> {
    let mut set = Vec::with_capacity(6);
    for component in 0..6 {
        let mut voigt = [0.0; 6];
        voigt[component] = strain;
        if let Ok(tensor) = voigt_to_tensor(voigt) {
            set.push(tensor);
        }
    }
    set
}

/// Symmetry-reduced Voigt engineering strain tensors for a structure.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a non-positive or non-finite strain.
pub fn reduced_deformation_set(
    structure: &Structure,
    strain: f64,
) -> Result<Vec<[[f64; 3]; 3]>, Error> {
    symmetry_reduced_deformation_set(structure, strain)
}

fn stress_voigt(stress: [[f64; 3]; 3]) -> [f64; 6] {
    [
        stress[0][0],
        stress[1][1],
        stress[2][2],
        stress[1][2],
        stress[0][2],
        stress[0][1],
    ]
}

fn map_error(error: FfError) -> Error {
    match error {
        FfError::InvalidInput(message) => Error::InvalidInput(message),
        other => Error::InvalidInput(other.to_string()),
    }
}

fn inverse6(matrix: [[f64; 6]; 6]) -> Option<[[f64; 6]; 6]> {
    let mut augmented = [[0.0; 12]; 6];
    for row in 0..6 {
        for column in 0..6 {
            augmented[row][column] = matrix[row][column];
        }
        augmented[row][6 + row] = 1.0;
    }
    for pivot in 0..6 {
        let mut best = pivot;
        for row in (pivot + 1)..6 {
            if augmented[row][pivot].abs() > augmented[best][pivot].abs() {
                best = row;
            }
        }
        if augmented[best][pivot].abs() < 1e-14 {
            return None;
        }
        augmented.swap(pivot, best);
        let divisor = augmented[pivot][pivot];
        for column in 0..12 {
            augmented[pivot][column] /= divisor;
        }
        for row in 0..6 {
            if row == pivot {
                continue;
            }
            let factor = augmented[row][pivot];
            for column in 0..12 {
                augmented[row][column] -= factor * augmented[pivot][column];
            }
        }
    }
    let mut inverse = [[0.0; 6]; 6];
    for row in 0..6 {
        for column in 0..6 {
            inverse[row][column] = augmented[row][6 + column];
        }
    }
    Some(inverse)
}
