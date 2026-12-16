//! Metropolis grand-canonical Monte Carlo (Task 23.2.1).
//!
//! Insertions, deletions, translations and rotations follow the Frenkel-Smit
//! acceptance rules with the ideal-gas fugacity `f = P` and the host-guest
//! plus guest-guest Lennard-Jones and direct Coulomb energy. Block averages
//! over the production run give the loading and its standard error. Ewald
//! electrostatics and Peng-Robinson fugacity remain open (Task 23.2.1); the
//! result is a screening isotherm, not yet RASPA parity.

use serde::{Deserialize, Serialize};
use xtalforge_core::{Error, Structure, elements::mass_of};

use super::{
    AVOGADRO, CUTOFF, KB_EV, apply, for_each_image_distance, force_field, guest_by_name,
    guest_energy, rotation,
};

/// Coulomb constant in eV * Angstrom / e^2.
const COULOMB: f64 = 14.399_645_478_6;
/// Translation trial displacement in Angstrom.
const TRANSLATION: f64 = 0.15;
/// Rotation trial angle in radians.
const ROTATION: f64 = 0.25;
/// Constant conversion: 1 bar in Pa.
const BAR_TO_PA: f64 = 1e5;
/// Cubic Angstrom per cubic metre.
const A3_PER_M3: f64 = 1e-30;
/// Cubic centimetres at STP per mole of ideal gas.
const MOLAR_VOLUME_STP: f64 = 22_414.0;
/// Dalton per gram.
const DALTON: f64 = 1.660_539_066_60e-24;

/// GCMC options for a single component.
#[derive(Debug, Clone, PartialEq)]
pub struct GcmcOptions {
    /// Temperature in K.
    pub temperature: f64,
    /// Pressure points in bar.
    pub pressures: Vec<f64>,
    /// Monte Carlo steps per pressure.
    pub steps: usize,
    /// Deterministic seed.
    pub seed: u64,
}

/// One isotherm point.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IsothermPoint {
    /// Mean loading in molecules per cell.
    pub loading: f64,
    /// Standard error of `loading` from the block averages.
    #[serde(default)]
    pub loading_error: f64,
    /// Mean loading in mol/kg of framework.
    #[serde(default)]
    pub loading_mol_per_kg: f64,
    /// Mean loading in cm^3 (STP)/g of framework.
    #[serde(default)]
    pub loading_cm3_stp_per_g: f64,
    /// Mean host-guest energy of the adsorbed molecules in eV.
    #[serde(default)]
    pub mean_energy: f64,
    /// Standard error of `mean_energy` from the block averages.
    #[serde(default)]
    pub mean_energy_error: f64,
    /// Heat of adsorption in eV (positive for exothermic).
    #[serde(default)]
    pub heat_of_adsorption: f64,
    /// Pressure in bar.
    pub pressure: f64,
    /// Accepted moves divided by attempted moves.
    pub acceptance: f64,
}

/// A single-component GCMC isotherm.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Isotherm {
    /// Guest name.
    pub guest: String,
    /// Temperature in K.
    pub temperature: f64,
    /// Isotherm points.
    pub points: Vec<IsothermPoint>,
}

#[derive(Debug, Clone, Copy)]
struct Placement {
    frac: [f64; 3],
    angles: [f64; 3],
}

#[derive(Debug, Clone, Copy)]
struct Molecule {
    placement: Placement,
    host_energy: f64,
}

fn splitmix(seed: u64) -> impl FnMut() -> f64 {
    let mut state = seed;
    move || {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (z ^ (z >> 31)) as f64 / u64::MAX as f64
    }
}

fn determinant(matrix: [[f64; 3]; 3]) -> f64 {
    matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0])
}

fn guest_atom_frac(
    force_field: &super::HostGuestForceField,
    guest: &super::Guest,
    placement: Placement,
) -> Vec<([f64; 3], f64, f64, f64)> {
    let rotation = rotation(placement.angles);
    guest
        .atoms
        .iter()
        .map(|atom| {
            let offset = apply(rotation, atom.position);
            let frac = [
                placement.frac[0]
                    + offset[0] * force_field.inverse[0][0]
                    + offset[1] * force_field.inverse[1][0]
                    + offset[2] * force_field.inverse[2][0],
                placement.frac[1]
                    + offset[0] * force_field.inverse[0][1]
                    + offset[1] * force_field.inverse[1][1]
                    + offset[2] * force_field.inverse[2][1],
                placement.frac[2]
                    + offset[0] * force_field.inverse[0][2]
                    + offset[1] * force_field.inverse[1][2]
                    + offset[2] * force_field.inverse[2][2],
            ];
            (frac, atom.sigma, atom.epsilon_k, atom.charge)
        })
        .collect()
}

fn pair_energy(
    force_field: &super::HostGuestForceField,
    first: &[([f64; 3], f64, f64, f64)],
    second: &[([f64; 3], f64, f64, f64)],
) -> f64 {
    let mut energy = 0.0;
    for (frac_a, sigma_a, epsilon_a, charge_a) in first {
        for (frac_b, sigma_b, epsilon_b, charge_b) in second {
            let delta = [
                frac_a[0] - frac_b[0],
                frac_a[1] - frac_b[1],
                frac_a[2] - frac_b[2],
            ];
            let sigma = 0.5 * (sigma_a + sigma_b);
            let epsilon = (epsilon_a * epsilon_b).sqrt();
            for_each_image_distance(
                delta,
                force_field.matrix,
                force_field.inverse,
                CUTOFF,
                |distance| {
                    let distance = distance.max(1e-6);
                    let ratio = sigma / distance;
                    let ratio6 = ratio.powi(6);
                    energy += 4.0 * epsilon * (ratio6 * ratio6 - ratio6) * KB_EV;
                    energy += COULOMB * charge_a * charge_b / distance;
                },
            );
        }
    }
    energy
}

fn framework_mass(structure: &Structure) -> Result<f64, Error> {
    let cell = structure.p1()?;
    let mut mass = 0.0;
    for atom in &cell.atoms {
        mass += mass_of(&atom.element)? * atom.occupancy;
    }
    Ok(mass * DALTON)
}

fn block_error(samples: &[f64]) -> (f64, f64) {
    if samples.is_empty() {
        return (0.0, 0.0);
    }
    let mean = samples.iter().sum::<f64>() / samples.len() as f64;
    let block_length = (samples.len() / 20).max(1);
    let blocks = samples.len() / block_length;
    if blocks < 2 {
        return (mean, 0.0);
    }
    let mut block_means = Vec::with_capacity(blocks);
    for block in 0..blocks {
        let slice = &samples[block * block_length..(block + 1) * block_length];
        block_means.push(slice.iter().sum::<f64>() / block_length as f64);
    }
    let block_mean = block_means.iter().sum::<f64>() / block_means.len() as f64;
    let mut variance = 0.0;
    for value in &block_means {
        let delta = value - block_mean;
        variance += delta * delta;
    }
    variance /= (block_means.len() - 1) as f64;
    (mean, (variance / block_means.len() as f64).sqrt())
}

fn accept(random: &mut impl FnMut() -> f64, delta: f64, beta: f64, prefactor: f64) -> bool {
    if prefactor <= 0.0 || !prefactor.is_finite() {
        return false;
    }
    let exponent = (prefactor.ln() - beta * delta).min(0.0);
    random() < exponent.exp()
}

/// Grand-canonical Monte Carlo isotherm with detailed balance.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for invalid options or a missing guest, or
/// the errors of the host force field and framework mass.
pub fn gcmc_isotherm(
    structure: &Structure,
    guest_name: &str,
    options: &GcmcOptions,
) -> Result<Isotherm, Error> {
    if !options.temperature.is_finite() || options.temperature <= 0.0 {
        return Err(Error::InvalidInput(
            "temperature must be positive and finite".to_owned(),
        ));
    }
    if options.pressures.is_empty() || options.steps < 2 {
        return Err(Error::InvalidInput(
            "GCMC needs pressures and at least two steps".to_owned(),
        ));
    }
    let force_field = force_field(structure)?;
    let guest = guest_by_name(&force_field, guest_name)?;
    let volume = determinant(force_field.matrix).abs();
    if !volume.is_finite() || volume <= 0.0 {
        return Err(Error::InvalidInput("the cell volume is invalid".to_owned()));
    }
    let beta = 1.0 / (KB_EV * options.temperature);
    let kt_joule = KB_EV * options.temperature * 1.602_176_634e-19;
    let per_bar = BAR_TO_PA / kt_joule * A3_PER_M3;
    let mass = framework_mass(structure)?;
    if mass <= 0.0 {
        return Err(Error::InvalidInput(
            "the framework has no positive mass".to_owned(),
        ));
    }
    let equilibration = options.steps / 3;
    let sample_every = (options.steps / 200).max(1);
    let mut points = Vec::with_capacity(options.pressures.len());
    for &pressure in &options.pressures {
        if !pressure.is_finite() || pressure <= 0.0 {
            return Err(Error::InvalidInput(
                "pressures must be positive and finite".to_owned(),
            ));
        }
        let activity = pressure * per_bar;
        let mut random = splitmix(options.seed ^ pressure.to_bits());
        let mut molecules: Vec<Molecule> = Vec::new();
        let mut accepted = 0usize;
        let mut attempted = 0usize;
        let mut samples = Vec::new();
        let mut energies = Vec::new();
        for step in 0..options.steps {
            attempted += 1;
            let choice = random();
            let mut delta = 0.0;
            let mut prefactor = 1.0;
            let mut apply_move: Option<(usize, Molecule)> = None;
            let mut remove: Option<usize> = None;
            let mut insert: Option<Molecule> = None;
            if choice < 0.4 && !molecules.is_empty() {
                let index = (random() * molecules.len() as f64) as usize % molecules.len();
                let old = molecules[index];
                let mut placement = old.placement;
                let shift = [
                    (random() - 0.5) * TRANSLATION,
                    (random() - 0.5) * TRANSLATION,
                    (random() - 0.5) * TRANSLATION,
                ];
                for axis in 0..3 {
                    placement.frac[axis] += shift[0] * force_field.inverse[0][axis]
                        + shift[1] * force_field.inverse[1][axis]
                        + shift[2] * force_field.inverse[2][axis];
                }
                let rotation_step = [
                    (random() - 0.5) * ROTATION,
                    (random() - 0.5) * ROTATION,
                    (random() - 0.5) * ROTATION,
                ];
                for (axis, step) in rotation_step.iter().enumerate() {
                    placement.angles[axis] += step;
                }
                let host = guest_energy(&force_field, guest, placement.frac, placement.angles);
                let atoms_new = guest_atom_frac(&force_field, guest, placement);
                let atoms_old = guest_atom_frac(&force_field, guest, old.placement);
                let mut old_pairs = 0.0;
                let mut new_pairs = 0.0;
                for (other_index, other) in molecules.iter().enumerate() {
                    if other_index == index {
                        continue;
                    }
                    let atoms_other = guest_atom_frac(&force_field, guest, other.placement);
                    old_pairs += pair_energy(&force_field, &atoms_old, &atoms_other);
                    new_pairs += pair_energy(&force_field, &atoms_new, &atoms_other);
                }
                delta = (host + new_pairs) - (old.host_energy + old_pairs);
                apply_move = Some((
                    index,
                    Molecule {
                        placement,
                        host_energy: host,
                    },
                ));
            } else if choice < 0.7 {
                let placement = Placement {
                    frac: [random(), random(), random()],
                    angles: [
                        random() * std::f64::consts::TAU,
                        random() * std::f64::consts::TAU,
                        random() * std::f64::consts::TAU,
                    ],
                };
                let host = guest_energy(&force_field, guest, placement.frac, placement.angles);
                let atoms_new = guest_atom_frac(&force_field, guest, placement);
                let mut pairs = 0.0;
                for other in &molecules {
                    let atoms_other = guest_atom_frac(&force_field, guest, other.placement);
                    pairs += pair_energy(&force_field, &atoms_new, &atoms_other);
                }
                delta = host + pairs;
                prefactor = activity * volume / (molecules.len() as f64 + 1.0);
                insert = Some(Molecule {
                    placement,
                    host_energy: host,
                });
            } else if !molecules.is_empty() {
                let index = (random() * molecules.len() as f64) as usize % molecules.len();
                let old = molecules[index];
                let atoms_old = guest_atom_frac(&force_field, guest, old.placement);
                let mut pairs = 0.0;
                for (other_index, other) in molecules.iter().enumerate() {
                    if other_index == index {
                        continue;
                    }
                    let atoms_other = guest_atom_frac(&force_field, guest, other.placement);
                    pairs += pair_energy(&force_field, &atoms_old, &atoms_other);
                }
                delta = -(old.host_energy + pairs);
                prefactor = molecules.len() as f64 / (activity * volume);
                remove = Some(index);
            }
            if accept(&mut random, delta, beta, prefactor) {
                accepted += 1;
                if let Some((index, molecule)) = apply_move {
                    molecules[index] = molecule;
                } else if let Some(index) = remove {
                    molecules.swap_remove(index);
                } else if let Some(molecule) = insert {
                    molecules.push(molecule);
                }
            }
            if step >= equilibration && step % sample_every == 0 {
                samples.push(molecules.len() as f64);
                if !molecules.is_empty() {
                    energies.push(
                        molecules.iter().map(|m| m.host_energy).sum::<f64>()
                            / molecules.len() as f64,
                    );
                }
            }
        }
        let (loading, loading_error) = block_error(&samples);
        let (mean_energy, mean_energy_error) = block_error(&energies);
        points.push(IsothermPoint {
            loading,
            loading_error,
            loading_mol_per_kg: loading / AVOGADRO / mass * 1000.0,
            loading_cm3_stp_per_g: loading * MOLAR_VOLUME_STP / AVOGADRO / mass,
            mean_energy,
            mean_energy_error,
            heat_of_adsorption: -mean_energy,
            pressure,
            acceptance: accepted as f64 / attempted.max(1) as f64,
        });
    }
    Ok(Isotherm {
        guest: guest.name.clone(),
        temperature: options.temperature,
        points,
    })
}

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
