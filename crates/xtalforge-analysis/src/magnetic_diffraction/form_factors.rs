//! Magnetic form factors for neutron diffraction (Task 19.3.2).
//!
//! The International Tables for Crystallography Vol. C section 4.4.5
//! coefficients are embedded in `data/magnetic_form_factors.json` for the
//! magnetic ions (labels such as `Fe2`, `Fe3`, `Mn2`, `Gd3`).

use std::collections::BTreeMap;
use std::sync::OnceLock;

use serde::Deserialize;
use xtalforge_core::{Error, Lattice, MagneticMoment, Site};

const MAGNETIC_FORM_FACTORS: &str = include_str!("../../data/magnetic_form_factors.json");

#[derive(Deserialize)]
struct MagneticFormFactorTable {
    ions: BTreeMap<String, MagneticCoefficients>,
}

#[derive(Deserialize)]
struct MagneticCoefficients {
    j0: [f64; 7],
    j2: [f64; 7],
}

fn magnetic_table() -> Option<&'static BTreeMap<String, MagneticCoefficients>> {
    static TABLE: OnceLock<Option<BTreeMap<String, MagneticCoefficients>>> = OnceLock::new();
    TABLE
        .get_or_init(|| {
            serde_json::from_str::<MagneticFormFactorTable>(MAGNETIC_FORM_FACTORS)
                .ok()
                .map(|table| table.ions)
        })
        .as_ref()
}

fn evaluate_j0(coefficients: &[f64; 7], s: f64) -> f64 {
    let s2 = s * s;
    coefficients[0] * (-coefficients[1] * s2).exp()
        + coefficients[2] * (-coefficients[3] * s2).exp()
        + coefficients[4] * (-coefficients[5] * s2).exp()
        + coefficients[6]
}

/// Converts a magnetic moment to Cartesian components in Bohr magnetons.
///
/// [`MagneticMoment::components`] are projections onto the unit vectors along
/// the direct lattice vectors `a`, `b` and `c`; this function multiplies them
/// by those unit vectors.
#[must_use]
pub fn magnetic_moment_cartesian(lattice: &Lattice, moment: &MagneticMoment) -> [f64; 3] {
    let [ma, mb, mc] = moment.components();
    let [a, b, c] = lattice.matrix();
    let [length_a, length_b, length_c] = lattice.lengths();
    let [ax, ay, az] = a;
    let [bx, by, bz] = b;
    let [cx, cy, cz] = c;
    [
        ma * ax / length_a + mb * bx / length_b + mc * cx / length_c,
        ma * ay / length_a + mb * by / length_b + mc * cy / length_c,
        ma * az / length_a + mb * bz / length_b + mc * cz / length_c,
    ]
}

/// Returns the moment of a site, when present.
///
/// This is a thin re-export of [`Site::magnetic_moment`] that keeps the
/// diffraction entry points independent of the `Site` construction API.
#[must_use]
pub fn site_moment(site: &Site) -> Option<MagneticMoment> {
    site.magnetic_moment()
}

/// Magnetic form factor at `s = sin(theta) / lambda` in inverse Angstrom.
///
/// An ion label such as `"Fe3"` selects the International Tables C 4.4.5
/// `j0` coefficients; any other symbol uses the normalized free-atom X-ray
/// form factor, `f_x(s) / f_x(0)`, clipped to `[0, 1]`.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an unknown element, a non-finite or
/// negative `s`, or a form factor that cannot be normalized.
pub fn magnetic_form_factor(symbol: &str, s: f64) -> Result<f64, Error> {
    if !s.is_finite() || s < 0.0 {
        return Err(Error::InvalidInput(format!(
            "s must be non-negative and finite, got {s}"
        )));
    }
    if let Some(coefficients) = magnetic_table().and_then(|table| table.get(symbol)) {
        return Ok(evaluate_j0(&coefficients.j0, s));
    }
    let zero = crate::scattering::xray_form_factor(symbol, 0.0)?;
    let value = crate::scattering::xray_form_factor(symbol, s)?;
    if !zero.is_finite() || zero <= 0.0 || !value.is_finite() {
        return Err(Error::InvalidInput(format!(
            "the magnetic form factor of {symbol} is not finite"
        )));
    }
    Ok((value / zero).clamp(0.0, 1.0))
}

/// `j0` and `j2` coefficients of an ion label such as `"Fe3"`.
///
/// The arrays are `[A, a, B, b, C, c, D]`; `j0(s) = sum A exp(-a s^2) + D`
/// and `j2(s) = s^2 j0(s)` with the `j2` coefficients.
#[must_use]
pub fn magnetic_form_factor_coefficients(ion: &str) -> Option<([f64; 7], [f64; 7])> {
    magnetic_table()
        .and_then(|table| table.get(ion))
        .map(|coefficients| (coefficients.j0, coefficients.j2))
}

/// `<j0>` magnetic form factor of an ion label at `s = sin(theta) / lambda`.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a non-finite or negative `s`, or an
/// ion label that is not in the embedded International Tables table.
pub fn magnetic_form_factor_ion(ion: &str, s: f64) -> Result<f64, Error> {
    if !s.is_finite() || s < 0.0 {
        return Err(Error::InvalidInput(format!(
            "s must be non-negative and finite, got {s}"
        )));
    }
    let coefficients = magnetic_table()
        .and_then(|table| table.get(ion))
        .ok_or_else(|| Error::InvalidInput(format!("no magnetic form factor for ion {ion}")))?;
    Ok(evaluate_j0(&coefficients.j0, s))
}

/// `<j2>` magnetic form factor of an ion label at `s = sin(theta) / lambda`.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a non-finite or negative `s`, or an
/// ion label that is not in the embedded International Tables table.
pub fn magnetic_form_factor_j2(ion: &str, s: f64) -> Result<f64, Error> {
    if !s.is_finite() || s < 0.0 {
        return Err(Error::InvalidInput(format!(
            "s must be non-negative and finite, got {s}"
        )));
    }
    let coefficients = magnetic_table()
        .and_then(|table| table.get(ion))
        .ok_or_else(|| Error::InvalidInput(format!("no magnetic form factor for ion {ion}")))?;
    Ok(s * s * evaluate_j0(&coefficients.j2, s))
}
