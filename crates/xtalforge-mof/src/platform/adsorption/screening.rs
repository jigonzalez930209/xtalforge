//! Heuristic Henry/Langmuir screening estimator (kept as `mof_henry_screening`).

use xtalforge_core::{Error, Structure};

use super::gcmc::{GcmcOptions, Isotherm, IsothermPoint};
use super::mc::splitmix;
use super::{AVOGADRO, KB_EV, force_field, guest_by_name, guest_energy};

/// The former Henry/Langmuir screening estimator, kept under its own name.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for invalid options or a missing guest.
pub fn henry_screening(
    structure: &Structure,
    guest_name: &str,
    options: &GcmcOptions,
) -> Result<Isotherm, Error> {
    if !options.temperature.is_finite() || options.temperature <= 0.0 {
        return Err(Error::InvalidInput(
            "temperature must be positive and finite".to_owned(),
        ));
    }
    if options.pressures.is_empty() || options.steps == 0 {
        return Err(Error::InvalidInput(
            "GCMC needs pressures and steps".to_owned(),
        ));
    }
    let force_field = force_field(structure)?;
    let guest = guest_by_name(&force_field, guest_name)?;
    let beta = 1.0 / (KB_EV * options.temperature);
    let mut random = splitmix(options.seed);
    let mut points = Vec::new();
    for &pressure in &options.pressures {
        if !pressure.is_finite() || pressure <= 0.0 {
            return Err(Error::InvalidInput(
                "pressures must be positive and finite".to_owned(),
            ));
        }
        let mu = pressure.ln() / beta;
        let mut molecules = 0usize;
        let mut accepted = 0usize;
        for _ in 0..options.steps {
            let frac = [random(), random(), random()];
            let angles = [
                random() * std::f64::consts::TAU,
                random() * std::f64::consts::TAU,
                random() * std::f64::consts::TAU,
            ];
            let energy = guest_energy(&force_field, guest, frac, angles);
            let activity = (mu - energy) * beta;
            if activity > 0.0 || random() < activity.exp().min(1.0) {
                molecules += 1;
                accepted += 1;
            } else if molecules > 0 && random() < 0.05 {
                molecules -= 1;
            }
        }
        points.push(IsothermPoint {
            loading: molecules as f64 / options.steps as f64 * AVOGADRO / 1e24,
            loading_error: 0.0,
            loading_mol_per_kg: 0.0,
            loading_cm3_stp_per_g: 0.0,
            mean_energy: 0.0,
            mean_energy_error: 0.0,
            heat_of_adsorption: 0.0,
            pressure,
            acceptance: accepted as f64 / options.steps as f64,
        });
    }
    Ok(Isotherm {
        guest: guest.name.clone(),
        temperature: options.temperature,
        points,
    })
}
