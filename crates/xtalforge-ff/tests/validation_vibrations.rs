//! Vibrations and thermochemistry against ASE (Task 24.7.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Error as CoreError, Structure};
use xtalforge_ff::{
    Calculator, Error as FfError, HessianOptions, ThermoOptions, VibrationalModes, hessian,
    ideal_gas_thermochemistry, thermochemistry, vibrational_modes,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

struct LennardJones {
    epsilon: f64,
    sigma: f64,
    cutoff: f64,
}

impl Calculator for LennardJones {
    fn name(&self) -> &'static str {
        "lj-cluster"
    }

    fn energy(&self, structure: &Structure) -> Result<f64, FfError> {
        Ok(self.energy_forces(structure)?.0)
    }

    fn energy_forces(&self, structure: &Structure) -> Result<(f64, Vec<[f64; 3]>), FfError> {
        let p1 = structure.p1().map_err(map_core)?;
        let points = p1
            .atoms
            .iter()
            .map(|atom| p1.lattice.to_cart(atom.frac))
            .collect::<Vec<_>>();
        let shift = 4.0
            * self.epsilon
            * ((self.sigma / self.cutoff).powi(12) - (self.sigma / self.cutoff).powi(6));
        let mut energy = 0.0;
        let mut forces = vec![[0.0; 3]; points.len()];
        for i in 0..points.len() {
            for j in (i + 1)..points.len() {
                let delta = [
                    points[i][0] - points[j][0],
                    points[i][1] - points[j][1],
                    points[i][2] - points[j][2],
                ];
                let distance =
                    (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
                if distance <= 0.0 || distance >= self.cutoff {
                    continue;
                }
                let ratio = self.sigma / distance;
                let inverse6 = ratio.powi(6);
                let inverse12 = inverse6 * inverse6;
                energy += 4.0 * self.epsilon * (inverse12 - inverse6) - shift;
                let magnitude =
                    24.0 * self.epsilon * (2.0 * inverse12 - inverse6) / (distance * distance);
                for axis in 0..3 {
                    let value = magnitude * delta[axis];
                    forces[i][axis] += value;
                    forces[j][axis] -= value;
                }
            }
        }
        Ok((energy, forces))
    }
}

fn map_core(error: CoreError) -> FfError {
    FfError::InvalidInput(error.to_string())
}

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn relative(actual: f64, expected: f64) -> f64 {
    if expected == 0.0 {
        actual.abs()
    } else {
        ((actual - expected) / expected).abs()
    }
}

fn structure(name: &str, positions: &serde_json::Value) -> Structure {
    let points = positions
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
        .map(|(index, point)| {
            (
                format!("H{index}"),
                [
                    point[0].as_f64().unwrap(),
                    point[1].as_f64().unwrap(),
                    point[2].as_f64().unwrap(),
                ],
            )
        })
        .collect::<Vec<_>>();
    Structure::molecule(name, &points, 10.0).unwrap()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/vibrations.json")).unwrap()
}

fn lj7<'a>(reference: &'a ReferenceFile) -> &'a serde_json::Value {
    reference
        .cases
        .iter()
        .find(|case| case["name"] == "lj7")
        .unwrap()
}

fn ase_modes(case: &serde_json::Value, n_atoms: usize) -> VibrationalModes {
    let physical = case["frequencies"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_f64().unwrap())
        .collect::<Vec<_>>();
    let rigid = case["rigid_modes"].as_u64().unwrap() as usize;
    let mut frequencies = vec![0.0; rigid];
    frequencies.extend(physical);
    let n_modes = frequencies.len();
    VibrationalModes {
        frequencies,
        modes: vec![vec![[0.0; 3]; n_atoms]; n_modes],
        zero_modes: (0..rigid).collect(),
        imaginary: Vec::new(),
    }
}

#[test]
fn lj7_frequencies_match_ase() {
    let reference = fixture();
    let frequency_tolerance = reference.tolerance("frequency_cm").unwrap();
    let case = lj7(&reference);
    let structure = structure("lj7", &case["positions"]);
    let calculator = LennardJones {
        epsilon: 1.0,
        sigma: 1.0,
        cutoff: 3.0,
    };
    let options = HessianOptions::molecule();
    let hessian = hessian(&calculator, &structure, &options).unwrap();
    let modes = vibrational_modes(&hessian, &structure, &options).unwrap();
    assert_eq!(
        modes.zero_modes.len(),
        6,
        "three translations and rotations"
    );
    assert!(modes.imaginary.is_empty(), "LJ7 must be a minimum");
    let expected = case["frequencies"].as_array().unwrap();
    assert_eq!(modes.real_modes().count(), expected.len());
    let mut worst = 0.0_f64;
    for ((_, actual), expected) in modes.real_modes().zip(expected) {
        let expected = expected.as_f64().unwrap();
        let error = (actual - expected).abs();
        worst = worst.max(error);
        assert!(
            error <= frequency_tolerance,
            "frequency {actual} vs {expected} (error {error})"
        );
    }
    let _ = record(Measurement::new(
        "ff_vibrations",
        "LJ7",
        "L2",
        "ASE 3.29.0 Vibrations",
        "max_frequency_error_cm",
        worst,
        frequency_tolerance,
    ));
}

#[test]
fn lj7_thermochemistry_matches_ase_on_the_same_frequencies() {
    let reference = fixture();
    let tolerance = reference.tolerance("thermo_relative").unwrap();
    let entropy_tolerance = reference.tolerance("entropy_relative").unwrap();
    let case = lj7(&reference);
    let structure = structure("lj7", &case["positions"]);
    let modes = ase_modes(case, 7);
    let options = ThermoOptions {
        temperature: 298.15,
        pressure: 1.0,
    };
    let mut worst = 0.0_f64;
    let harmonic = thermochemistry(&modes.frequencies, &options).unwrap();
    let expected = &case["harmonic"];
    for (actual, key, limit) in [
        (harmonic.zpe, "zpe", tolerance),
        (
            harmonic.zpe + harmonic.thermal_u,
            "internal_energy",
            tolerance,
        ),
        (harmonic.entropy, "entropy", entropy_tolerance),
        (harmonic.helmholtz(298.15), "helmholtz", tolerance),
    ] {
        let expected = expected[key].as_f64().unwrap();
        let error = relative(actual, expected);
        worst = worst.max(error / limit);
        assert!(
            error <= limit,
            "harmonic {key}: {actual} vs {expected} (relative {error})"
        );
    }
    let ideal = ideal_gas_thermochemistry(&structure, &modes, &options).unwrap();
    let expected = &case["ideal_gas"];
    for (actual, key, limit) in [
        (ideal.zpe + ideal.thermal_u, "internal_energy", tolerance),
        (ideal.zpe + ideal.thermal_h, "enthalpy", tolerance),
        (ideal.entropy, "entropy", entropy_tolerance),
        (ideal.gibbs, "gibbs", tolerance),
    ] {
        let expected = expected[key].as_f64().unwrap();
        let error = relative(actual, expected);
        worst = worst.max(error / limit);
        assert!(
            error <= limit,
            "ideal-gas {key}: {actual} vs {expected} (relative {error})"
        );
    }
    let _ = record(Measurement::new(
        "ff_thermo",
        "LJ7 harmonic and ideal gas",
        "L2",
        "ASE 3.29.0 HarmonicThermo and IdealGasThermo",
        "max_relative_error_over_tolerance",
        worst,
        1.0,
    ));
}

#[test]
fn synthetic_thermochemistry_cases_match_ase() {
    let reference = fixture();
    let tolerance = reference.tolerance("thermo_relative").unwrap();
    let entropy_tolerance = reference.tolerance("entropy_relative").unwrap();
    let mut worst = 0.0_f64;
    let mut compared = 0usize;
    for case in &reference.cases {
        if case["name"] == "lj7" {
            continue;
        }
        let frequencies = case["frequencies"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect::<Vec<_>>();
        let options = ThermoOptions {
            temperature: case["temperature"].as_f64().unwrap(),
            pressure: 1.0,
        };
        let result = thermochemistry(&frequencies, &options).unwrap();
        for (actual, key, limit) in [
            (result.zpe, "zpe", tolerance),
            (result.zpe + result.thermal_u, "internal_energy", tolerance),
            (result.entropy, "entropy", entropy_tolerance),
            (
                result.helmholtz(options.temperature),
                "helmholtz",
                tolerance,
            ),
        ] {
            let expected = case[key].as_f64().unwrap();
            let error = relative(actual, expected);
            worst = worst.max(error / limit);
            assert!(
                error <= limit,
                "{} {key}: {actual} vs {expected} (relative {error})",
                case["name"]
            );
        }
        compared += 1;
    }
    assert!(compared >= 2);
    let _ = record(Measurement::new(
        "ff_thermo",
        "synthetic frequency sets",
        "L2",
        "ASE 3.29.0 HarmonicThermo",
        "max_relative_error_over_tolerance",
        worst,
        1.0,
    ));
}
