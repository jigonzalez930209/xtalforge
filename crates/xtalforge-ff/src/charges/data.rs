//! Element parameters for QEq and EQeq.
//!
//! **QEq.** The `chi`, `hardness` and `radius` columns are the Rappé-Goddard
//! electronegativity, idempotential and Gaussian screening radius in eV and
//! Angstrom, as tabulated in Open Babel `qeq.txt` (factual values from
//! Rappé and Goddard, J. Phys. Chem. 95 (1991) 3358). The radius gives the
//! Gaussian charge interaction `erf(r / sqrt(radius_i^2 + radius_j^2)) / r`.
//!
//! **EQeq.** The rows are `[EA, IE1, IE2, IE3, IE4, IE5]` in eV from the NIST
//! ionisation data as compiled by the EQeq reference, with the reference's
//! charge-centre table (Mg 2, V 4, Co 2, Ni 2, Cu 2, Zn 2, Zr 4; zero for the
//! other elements). Missing entries are represented by zero, matching the
//! reference program's data handling. An element outside the table is an
//! explicit [`crate::Error::UnknownElement`], never a guessed number.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use serde::Deserialize;

use crate::Error;

const QEQ_JSON: &str = include_str!("../../data/qeq.json");
const EQEQ_JSON: &str = include_str!("../../data/eqeq.json");

/// One QEq parameter set.
#[derive(Debug, Clone, Copy, PartialEq)]
pub(crate) struct QeqParams {
    /// Electronegativity in eV.
    pub chi: f64,
    /// Idempotential (hardness) in eV.
    pub hardness: f64,
    /// Gaussian screening radius in Angstrom.
    pub radius: f64,
}

#[derive(Debug, Deserialize)]
struct QeqFile {
    parameters: Vec<QeqRow>,
}

#[derive(Debug, Deserialize)]
struct QeqRow {
    element: String,
    chi: f64,
    hardness: f64,
    radius: f64,
}

impl QeqFile {
    fn lookup(&self, element: &str) -> Option<QeqParams> {
        self.parameters
            .iter()
            .find(|row| row.element == element)
            .map(|row| QeqParams {
                chi: row.chi,
                hardness: row.hardness,
                radius: row.radius,
            })
    }
}

fn qeq_table() -> Result<&'static QeqFile, Error> {
    static TABLE: OnceLock<Option<QeqFile>> = OnceLock::new();
    TABLE
        .get_or_init(|| serde_json::from_str(QEQ_JSON).ok())
        .as_ref()
        .ok_or_else(|| Error::Data("the embedded QEq parameter table is invalid".to_owned()))
}

/// QEq parameters for one element.
pub(crate) fn qeq_params(element: &str) -> Result<QeqParams, Error> {
    let symbol = if element == "D" { "H" } else { element };
    qeq_table()?
        .lookup(symbol)
        .ok_or_else(|| Error::UnknownElement(symbol.to_owned()))
}

#[derive(Debug, Deserialize)]
struct EqeqFile {
    centres: BTreeMap<String, i32>,
    elements: Vec<EqeqRow>,
}

#[derive(Debug, Deserialize)]
struct EqeqRow {
    element: String,
    values: [f64; 6],
}

impl EqeqFile {
    fn lookup(&self, element: &str) -> Option<&EqeqRow> {
        self.elements.iter().find(|row| row.element == element)
    }

    fn centre(&self, element: &str) -> i32 {
        self.centres.get(element).copied().unwrap_or(0)
    }
}

fn eqeq_table() -> Result<&'static EqeqFile, Error> {
    static TABLE: OnceLock<Option<EqeqFile>> = OnceLock::new();
    TABLE
        .get_or_init(|| serde_json::from_str(EQEQ_JSON).ok())
        .as_ref()
        .ok_or_else(|| Error::Data("the embedded EQeq parameter table is invalid".to_owned()))
}

/// Hydrogen's electron affinity as EQeq uses it, in eV.
///
/// The measured 0.754 eV makes hydrogen far too ready to take an electron;
/// the published method substitutes -2.0 eV, and the reference implementation
/// documents it as a parameter of the method rather than an atomic property.
const HYDROGEN_AFFINITY: f64 = -2.0;

/// EQeq `(chi, hardness)` in eV for one element, moved to `Q = 0`.
///
/// `centre` overrides the reference charge centre when the framework's
/// oxidation state is known to differ from the common one.
pub(crate) fn eqeq_params(element: &str, centre: Option<i32>) -> Result<(f64, f64), Error> {
    let symbol = if element == "D" { "H" } else { element };
    let table = eqeq_table()?;
    let row = table
        .lookup(symbol)
        .ok_or_else(|| Error::UnknownElement(symbol.to_owned()))?;
    let centre = centre.unwrap_or_else(|| table.centre(symbol));
    if centre < 0 {
        return Err(Error::InvalidInput(format!(
            "EQeq cannot expand {symbol} about a negative charge"
        )));
    }
    let index = usize::try_from(centre).map_err(|_| {
        Error::InvalidInput(format!("EQeq charge centre for {symbol} is too large"))
    })?;
    let below_index = index;
    let above_index = index + 1;
    let mut below = *row.values.get(below_index).ok_or_else(|| {
        Error::InvalidInput(format!(
            "EQeq has no ionisation energy for {symbol} about charge {centre:+}"
        ))
    })?;
    let above = *row.values.get(above_index).ok_or_else(|| {
        Error::InvalidInput(format!(
            "EQeq has no ionisation energy for {symbol} about charge {centre:+}"
        ))
    })?;
    if symbol == "H" && centre == 0 {
        below = HYDROGEN_AFFINITY;
    }
    if !below.is_finite() || !above.is_finite() {
        return Err(Error::InvalidInput(format!(
            "EQeq has no ionisation energy for {symbol} about charge {centre:+}"
        )));
    }
    let hardness = above - below;
    Ok((
        0.5 * (above + below) - f64::from(centre) * hardness,
        hardness,
    ))
}
