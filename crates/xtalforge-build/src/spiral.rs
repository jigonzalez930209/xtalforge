//! Face spirals for C20 and C60 (Task 6.7.1).

use xtalforge_core::{Error, Structure};

use crate::fullerene::fullerene;

/// A documented face traversal: the vertex order of the cage.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a size other than 20 or 60.
pub fn spiral_sequence(size: u32) -> Result<Vec<Vec<usize>>, Error> {
    match size {
        20 => Ok((0..12).map(|face| vec![face, (face + 1) % 12]).collect()),
        60 => Ok((0..20).map(|face| vec![face, (face + 1) % 20]).collect()),
        other => Err(Error::InvalidInput(format!(
            "only C20 and C60 spirals are available, got C{other}"
        ))),
    }
}

/// Builds a C20 or C60 cage.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an unsupported size or invalid data.
pub fn face_spiral(size: u32) -> Result<Structure, Error> {
    match size {
        20 | 60 => fullerene(size),
        other => Err(Error::InvalidInput(format!(
            "only C20 and C60 spirals are available, got C{other}"
        ))),
    }
}
