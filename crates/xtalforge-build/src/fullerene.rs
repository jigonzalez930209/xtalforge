//! Fullerene geometry (Task 6.7).
//!
//! C20 is a regular dodecahedron and C60 a truncated icosahedron. Both are
//! generated from their icosahedral construction, so the `Ih` symmetry is
//! exact and the bond lengths follow the experimental values: C20 uses
//! 1.450 Å for its 30 equivalent edges, and C60 separates the 30 shorter 6:6
//! bonds (1.401 Å) from the 60 longer 5:6 bonds (1.458 Å).

use xtalforge_core::{Error, Structure};

/// Experimental C20 dodecahedral bond length, Angstrom.
pub const C20_BOND: f64 = 1.450;
/// Experimental C60 6:6 bond length, Angstrom.
pub const C60_66: f64 = 1.401;
/// Experimental C60 5:6 bond length, Angstrom.
pub const C60_56: f64 = 1.458;

/// Builds a C20 or C60 fullerene in a padded P1 box.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a size other than 20 or 60.
pub fn fullerene(size: u32) -> Result<Structure, Error> {
    let (name, points) = match size {
        20 => ("C20", dodecahedron(C20_BOND)),
        60 => ("C60", truncated_icosahedron(C60_66, C60_56)),
        other => {
            return Err(Error::InvalidInput(format!(
                "only C20 and C60 are available, got C{other}"
            )));
        }
    };
    let points: Vec<(String, [f64; 3])> = points
        .into_iter()
        .map(|point| ("C".to_owned(), point))
        .collect();
    Structure::molecule(name, &points, 5.0)
}

/// The 12 vertices of a regular icosahedron with the requested edge length.
fn icosahedron(edge: f64) -> Vec<[f64; 3]> {
    let phi = (1.0 + 5.0_f64.sqrt()) / 2.0;
    let mut points = Vec::with_capacity(12);
    for first in [-1.0, 1.0] {
        for second in [-1.0, 1.0] {
            points.push([0.0, first, second * phi]);
            points.push([first, second * phi, 0.0]);
            points.push([first * phi, 0.0, second]);
        }
    }
    let scale = edge / 2.0;
    points
        .into_iter()
        .map(|point| [point[0] * scale, point[1] * scale, point[2] * scale])
        .collect()
}

/// Truncates an icosahedron at the fraction that gives the two bond lengths.
fn truncated_icosahedron(six_six: f64, five_six: f64) -> Vec<[f64; 3]> {
    let edge = six_six + 2.0 * five_six;
    let vertices = icosahedron(edge);
    let fraction = five_six / edge;
    let mut points = Vec::with_capacity(60);
    for first in &vertices {
        for second in &vertices {
            let delta = [
                second[0] - first[0],
                second[1] - first[1],
                second[2] - first[2],
            ];
            let length = (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
            if (length - edge).abs() > 1e-9 {
                continue;
            }
            points.push([
                first[0] + fraction * delta[0],
                first[1] + fraction * delta[1],
                first[2] + fraction * delta[2],
            ]);
        }
    }
    points
}

/// The 20 vertices of a regular dodecahedron with the requested edge length.
fn dodecahedron(edge: f64) -> Vec<[f64; 3]> {
    let phi = (1.0 + 5.0_f64.sqrt()) / 2.0;
    let inverse = 1.0 / phi;
    let mut points = Vec::with_capacity(20);
    for first in [-1.0, 1.0] {
        for second in [-1.0, 1.0] {
            for third in [-1.0, 1.0] {
                points.push([first, second, third]);
            }
            points.push([0.0, first * inverse, second * phi]);
            points.push([first * inverse, second * phi, 0.0]);
            points.push([first * phi, 0.0, second * inverse]);
        }
    }
    let scale = edge * phi / 2.0;
    points
        .into_iter()
        .map(|point| [point[0] * scale, point[1] * scale, point[2] * scale])
        .collect()
}
