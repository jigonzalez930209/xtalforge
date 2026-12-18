#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed-size numeric kernels

//! Symmetry-reduced strain sets and stiffness reconstruction.

use xtalforge_core::{Error, Structure, voigt_to_tensor};
use xtalforge_symmetry::{SymmetryOptions, crystal_system, detect_symmetry};

/// Strain probe reduction selected from the detected crystal system.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum StrainScheme {
    Full,
    Cubic,
    Hexagonal,
    Tetragonal,
}

impl StrainScheme {
    pub(crate) fn components(self) -> &'static [usize] {
        match self {
            Self::Full => &[0, 1, 2, 3, 4, 5],
            Self::Cubic => &[0, 3],
            Self::Hexagonal => &[0, 2, 3],
            Self::Tetragonal => &[0, 2, 3, 5],
        }
    }

    /// Contracts the measured stress columns into a symmetric 6x6 stiffness.
    pub(crate) fn reconstruct(self, columns: &[[f64; 6]; 6]) -> Result<[[f64; 6]; 6], Error> {
        match self {
            Self::Full => {
                let mut stiffness = [[0.0_f64; 6]; 6];
                for row in 0..6 {
                    for column in 0..6 {
                        stiffness[row][column] = columns[column][row];
                    }
                }
                for row in 0..6 {
                    for column in (row + 1)..6 {
                        let value = 0.5 * (stiffness[row][column] + stiffness[column][row]);
                        stiffness[row][column] = value;
                        stiffness[column][row] = value;
                    }
                }
                Ok(stiffness)
            }
            Self::Cubic => {
                let c11 = columns[0][0];
                let c12 = 0.5 * (columns[0][1] + columns[0][2]);
                let c44 = columns[3][3];
                Ok([
                    [c11, c12, c12, 0.0, 0.0, 0.0],
                    [c12, c11, c12, 0.0, 0.0, 0.0],
                    [c12, c12, c11, 0.0, 0.0, 0.0],
                    [0.0, 0.0, 0.0, c44, 0.0, 0.0],
                    [0.0, 0.0, 0.0, 0.0, c44, 0.0],
                    [0.0, 0.0, 0.0, 0.0, 0.0, c44],
                ])
            }
            Self::Hexagonal => {
                let c11 = columns[0][0];
                let c12 = columns[0][1];
                let c13 = 0.5 * (columns[0][2] + columns[2][0]);
                let c33 = columns[2][2];
                let c44 = columns[3][3];
                let c66 = 0.5 * (c11 - c12);
                Ok([
                    [c11, c12, c13, 0.0, 0.0, 0.0],
                    [c12, c11, c13, 0.0, 0.0, 0.0],
                    [c13, c13, c33, 0.0, 0.0, 0.0],
                    [0.0, 0.0, 0.0, c44, 0.0, 0.0],
                    [0.0, 0.0, 0.0, 0.0, c44, 0.0],
                    [0.0, 0.0, 0.0, 0.0, 0.0, c66],
                ])
            }
            Self::Tetragonal => {
                let c11 = columns[0][0];
                let c12 = columns[0][1];
                let c13 = 0.5 * (columns[0][2] + columns[2][0]);
                let c33 = columns[2][2];
                let c44 = columns[3][3];
                let c66 = columns[5][5];
                Ok([
                    [c11, c12, c13, 0.0, 0.0, 0.0],
                    [c12, c11, c13, 0.0, 0.0, 0.0],
                    [c13, c13, c33, 0.0, 0.0, 0.0],
                    [0.0, 0.0, 0.0, c44, 0.0, 0.0],
                    [0.0, 0.0, 0.0, 0.0, c44, 0.0],
                    [0.0, 0.0, 0.0, 0.0, 0.0, c66],
                ])
            }
        }
    }
}

/// Detects the lattice system and the strain scheme for a structure.
pub(crate) fn detect_scheme(structure: &Structure, reduce: bool) -> (String, StrainScheme) {
    let mut lattice_system = "triclinic".to_owned();
    let mut scheme = StrainScheme::Full;
    if let Ok(dataset) = detect_symmetry(
        structure,
        SymmetryOptions {
            symprec: 0.05,
            ..SymmetryOptions::default()
        },
    ) {
        let system = crystal_system(dataset.number);
        lattice_system = system.to_owned();
        if reduce {
            scheme = match system {
                "cubic" => StrainScheme::Cubic,
                "hexagonal" => StrainScheme::Hexagonal,
                "tetragonal" if (89..=142).contains(&dataset.number) => StrainScheme::Tetragonal,
                _ => StrainScheme::Full,
            };
        }
    }
    (lattice_system, scheme)
}

/// Returns the symmetry-inequivalent Voigt engineering strain tensors.
///
/// The cubic, hexagonal and tetragonal groups use only the independent
/// uniaxial/shear directions needed to reconstruct the elastic matrix; lower
/// symmetry systems return all six Voigt deformations.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a non-positive or non-finite strain.
pub fn symmetry_reduced_deformation_set(
    structure: &Structure,
    strain: f64,
) -> Result<Vec<[[f64; 3]; 3]>, Error> {
    if !strain.is_finite() || strain <= 0.0 {
        return Err(Error::InvalidInput(
            "the elastic strain must be positive and finite".to_owned(),
        ));
    }
    let (_, scheme) = detect_scheme(structure, true);
    let mut set = Vec::with_capacity(scheme.components().len());
    for &component in scheme.components() {
        let mut voigt = [0.0_f64; 6];
        voigt[component] = strain;
        set.push(voigt_to_tensor(voigt)?);
    }
    Ok(set)
}
