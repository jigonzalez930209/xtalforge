//! Lennard-Jones argon dynamics against ASE (Task 24.7.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Error as CoreError, Lattice, Site, Structure, StructureBuilder};
use xtalforge_ff::{
    Calculator, Ensemble, Error as FfError, MdOptions, TrajectoryOptions, molecular_dynamics,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

struct PeriodicLennardJones {
    epsilon: f64,
    sigma: f64,
    cutoff: f64,
}

impl Calculator for PeriodicLennardJones {
    fn name(&self) -> &'static str {
        "lj-periodic"
    }

    fn energy(&self, structure: &Structure) -> Result<f64, FfError> {
        Ok(self.energy_forces(structure)?.0)
    }

    fn provides_stress(&self) -> bool {
        true
    }

    fn stress(&self, structure: &Structure) -> Result<Option<[[f64; 3]; 3]>, FfError> {
        let p1 = structure
            .p1()
            .map_err(|error: CoreError| FfError::InvalidInput(error.to_string()))?;
        let lattice = p1.lattice;
        let points = p1
            .atoms
            .iter()
            .map(|atom| lattice.to_cart(atom.frac))
            .collect::<Vec<_>>();
        let n = points.len();
        let mut virial = [[0.0; 3]; 3];
        for i in 0..n {
            for j in 0..n {
                for a in -1..=1 {
                    for b in -1..=1 {
                        for c in -1..=1 {
                            if i == j && a == 0 && b == 0 && c == 0 {
                                continue;
                            }
                            let image = lattice.to_cart([a as f64, b as f64, c as f64]);
                            let delta = [
                                points[j][0] + image[0] - points[i][0],
                                points[j][1] + image[1] - points[i][1],
                                points[j][2] + image[2] - points[i][2],
                            ];
                            let distance =
                                (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2])
                                    .sqrt();
                            if distance <= 0.0 || distance >= self.cutoff {
                                continue;
                            }
                            let ratio = self.sigma / distance;
                            let inverse6 = ratio.powi(6);
                            let inverse12 = inverse6 * inverse6;
                            let magnitude = 24.0 * self.epsilon * (2.0 * inverse12 - inverse6)
                                / (distance * distance);
                            // The energy gradient is +magnitude * delta; the
                            // stress is the negative virial over the volume,
                            // matching the UFF sign convention.
                            for row in 0..3 {
                                for column in 0..3 {
                                    virial[row][column] +=
                                        0.5 * magnitude * delta[row] * delta[column];
                                }
                            }
                        }
                    }
                }
            }
        }
        let volume = p1.lattice.volume().abs();
        let mut stress = [[0.0; 3]; 3];
        for row in 0..3 {
            for column in 0..3 {
                stress[row][column] = -virial[row][column] / volume * 160.217_663_4;
            }
        }
        Ok(Some(stress))
    }

    fn energy_forces(&self, structure: &Structure) -> Result<(f64, Vec<[f64; 3]>), FfError> {
        let p1 = structure
            .p1()
            .map_err(|error: CoreError| FfError::InvalidInput(error.to_string()))?;
        let lattice = p1.lattice;
        let points = p1
            .atoms
            .iter()
            .map(|atom| lattice.to_cart(atom.frac))
            .collect::<Vec<_>>();
        let n = points.len();
        let shift = 4.0
            * self.epsilon
            * ((self.sigma / self.cutoff).powi(12) - (self.sigma / self.cutoff).powi(6));
        let mut energy = 0.0;
        let mut forces = vec![[0.0; 3]; n];
        for i in 0..n {
            for j in 0..n {
                for a in -1..=1 {
                    for b in -1..=1 {
                        for c in -1..=1 {
                            if i == j && a == 0 && b == 0 && c == 0 {
                                continue;
                            }
                            let image = lattice.to_cart([a as f64, b as f64, c as f64]);
                            let delta = [
                                points[j][0] + image[0] - points[i][0],
                                points[j][1] + image[1] - points[i][1],
                                points[j][2] + image[2] - points[i][2],
                            ];
                            let distance =
                                (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2])
                                    .sqrt();
                            if distance <= 0.0 || distance >= self.cutoff {
                                continue;
                            }
                            let ratio = self.sigma / distance;
                            let inverse6 = ratio.powi(6);
                            let inverse12 = inverse6 * inverse6;
                            energy += 0.5 * (4.0 * self.epsilon * (inverse12 - inverse6) - shift);
                            let magnitude = 24.0 * self.epsilon * (2.0 * inverse12 - inverse6)
                                / (distance * distance);
                            for axis in 0..3 {
                                forces[i][axis] -= magnitude * delta[axis];
                            }
                        }
                    }
                }
            }
        }
        Ok((energy, forces))
    }
}

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/md_argon.json")).unwrap()
}

fn structure(case: &serde_json::Value) -> Structure {
    let cell = case["cell"].as_array().unwrap();
    let matrix = [
        [
            cell[0][0].as_f64().unwrap(),
            cell[0][1].as_f64().unwrap(),
            cell[0][2].as_f64().unwrap(),
        ],
        [
            cell[1][0].as_f64().unwrap(),
            cell[1][1].as_f64().unwrap(),
            cell[1][2].as_f64().unwrap(),
        ],
        [
            cell[2][0].as_f64().unwrap(),
            cell[2][1].as_f64().unwrap(),
            cell[2][2].as_f64().unwrap(),
        ],
    ];
    let lattice = Lattice::new(matrix).unwrap();
    let mut builder = StructureBuilder::new("Ar8", lattice);
    for (index, point) in case["initial_positions"]
        .as_array()
        .unwrap()
        .iter()
        .enumerate()
    {
        let cart = [
            point[0].as_f64().unwrap(),
            point[1].as_f64().unwrap(),
            point[2].as_f64().unwrap(),
        ];
        builder =
            builder.site(Site::new(format!("Ar{index}"), "Ar", lattice.to_frac(cart)).unwrap());
    }
    builder.build().unwrap()
}

#[test]
fn nve_trajectory_matches_ase() {
    let reference = fixture();
    let tolerance = reference.tolerance("trajectory_angstrom").unwrap();
    let case = &reference.cases[0];
    let calculator = PeriodicLennardJones {
        epsilon: case["epsilon"].as_f64().unwrap(),
        sigma: case["sigma"].as_f64().unwrap(),
        cutoff: case["cutoff"].as_f64().unwrap(),
    };
    let structure = structure(case);
    let options = MdOptions {
        ensemble: Ensemble::Nve,
        time_step_fs: case["time_step_fs"].as_f64().unwrap(),
        steps: case["steps"].as_u64().unwrap() as usize,
        seed: 1,
        initial_temperature: 0.0,
        sample_every: 1,
        trajectory: TrajectoryOptions::full(),
        wrap: false,
    };
    let result = molecular_dynamics(&calculator, &structure, &options).unwrap();
    assert!(!result.cancelled);
    let lattice = *structure.lattice();
    let expected = case["trajectory"].as_array().unwrap();
    assert_eq!(result.trajectory.len(), expected.len());
    let mut worst = 0.0_f64;
    for (frame, expected) in result.trajectory.frames.iter().zip(expected) {
        let positions = frame.positions.as_ref().unwrap();
        let expected = expected.as_array().unwrap();
        assert_eq!(positions.len(), expected.len());
        for (actual, expected) in positions.iter().zip(expected) {
            let mut delta = [
                actual[0] - expected[0].as_f64().unwrap(),
                actual[1] - expected[1].as_f64().unwrap(),
                actual[2] - expected[2].as_f64().unwrap(),
            ];
            for value in &mut delta {
                *value -= value.round();
            }
            let error = lattice.to_cart(delta);
            let error = (error[0] * error[0] + error[1] * error[1] + error[2] * error[2]).sqrt();
            worst = worst.max(error);
            assert!(
                error <= tolerance,
                "step {}: {actual:?} vs {expected:?} (error {error})",
                frame.step
            );
        }
    }
    let _ = record(Measurement::new(
        "md",
        "LJ argon NVE trajectory",
        "L2",
        "ASE 3.29.0 VelocityVerlet",
        "max_position_error_angstrom",
        worst,
        tolerance,
    ));
}

fn argon_case() -> (PeriodicLennardJones, Structure, serde_json::Value) {
    let reference = fixture();
    let case = reference.cases[0].clone();
    let calculator = PeriodicLennardJones {
        epsilon: case["epsilon"].as_f64().unwrap(),
        sigma: case["sigma"].as_f64().unwrap(),
        cutoff: case["cutoff"].as_f64().unwrap(),
    };
    let structure = structure(&case);
    (calculator, structure, case)
}

#[test]
fn nve_energy_drift_over_ten_picoseconds() {
    let (calculator, structure, _) = argon_case();
    let options = MdOptions {
        ensemble: Ensemble::Nve,
        time_step_fs: 1.0,
        steps: 10_000,
        seed: 1,
        initial_temperature: 300.0,
        sample_every: 10,
        trajectory: TrajectoryOptions::default(),
        wrap: false,
    };
    let result = molecular_dynamics(&calculator, &structure, &options).unwrap();
    assert!(!result.cancelled);
    assert_eq!(result.steps, 10_000);
    let drift = (result.final_energy - result.initial_energy).abs();
    let energies = result.total_energies();
    let spread = energies.iter().copied().fold(f64::NEG_INFINITY, f64::max)
        - energies.iter().copied().fold(f64::INFINITY, f64::min);
    assert!(drift < 1e-3, "NVE drift {drift} eV over 10 ps");
    assert!(spread < 1e-3, "NVE energy spread {spread} eV over 10 ps");
    let _ = record(Measurement::new(
        "md",
        "LJ argon NVE 10 ps",
        "L1",
        "energy conservation",
        "max_energy_drift_ev",
        drift.max(spread),
        1e-3,
    ));
}

#[test]
fn nvt_kinetic_energy_matches_the_canonical_ensemble() {
    let (calculator, structure, _) = argon_case();
    let temperature = 120.0;
    let dof = 3.0 * structure.sites().len() as f64 - 3.0;
    let kt = xtalforge_ff::KB_EV_PER_K * temperature;
    let expected_mean = 0.5 * dof * kt;
    let expected_variance = 0.5 * dof * kt * kt;
    let run = |ensemble: Ensemble| {
        molecular_dynamics(
            &calculator,
            &structure,
            &MdOptions {
                ensemble,
                time_step_fs: 0.5,
                steps: 40_000,
                seed: 11,
                initial_temperature: temperature,
                sample_every: 10,
                trajectory: TrajectoryOptions::default(),
                wrap: false,
            },
        )
        .unwrap()
    };
    let statistics = |kinetic: &[f64]| {
        let mean = kinetic.iter().sum::<f64>() / kinetic.len() as f64;
        let variance = kinetic
            .iter()
            .map(|value| (value - mean).powi(2))
            .sum::<f64>()
            / (kinetic.len() as f64 - 1.0);
        let block_means = kinetic
            .chunks(100)
            .map(|chunk| chunk.iter().sum::<f64>() / chunk.len() as f64)
            .collect::<Vec<_>>();
        let block_mean = block_means.iter().sum::<f64>() / block_means.len() as f64;
        let mean_error = (block_means
            .iter()
            .map(|value| (value - block_mean).powi(2))
            .sum::<f64>()
            / (block_means.len() as f64 - 1.0)
            / block_means.len() as f64)
            .sqrt();
        let block_variances = kinetic
            .chunks(100)
            .map(|chunk| {
                let chunk_mean = chunk.iter().sum::<f64>() / chunk.len() as f64;
                chunk
                    .iter()
                    .map(|value| (value - chunk_mean).powi(2))
                    .sum::<f64>()
                    / (chunk.len() as f64 - 1.0)
            })
            .collect::<Vec<_>>();
        // A Gaussian sample variance has SE(s^2) = s^2 sqrt(2 / (n - 1));
        // the number of blocks keeps the bound conservative for the
        // correlated series.
        let blocks = block_variances.len().max(2) as f64;
        let variance_error = variance * (2.0 / (blocks - 1.0)).sqrt();
        (mean, mean_error, variance, variance_error)
    };
    let mut worst = 0.0_f64;
    for ensemble in [
        Ensemble::NvtLangevin {
            temperature,
            friction: 0.05,
        },
        Ensemble::NvtNoseHoover {
            temperature,
            relaxation_fs: 100.0,
        },
    ] {
        let result = run(ensemble);
        let kinetic = result
            .samples
            .iter()
            .map(|sample| sample.kinetic_energy)
            .collect::<Vec<_>>();
        let (mean, mean_se, variance, variance_se) = statistics(&kinetic);
        let mean_error = (mean - expected_mean).abs();
        assert!(
            mean_error <= 3.0 * mean_se.max(1e-6),
            "mean kinetic {mean} vs {expected_mean}, error {mean_error}, 3 SE {}",
            3.0 * mean_se
        );
        let variance_error = (variance - expected_variance).abs();
        assert!(
            variance_error <= 3.0 * variance_se.max(1e-6),
            "variance {variance} vs {expected_variance}, error {variance_error}, 3 SE {}",
            3.0 * variance_se
        );
        worst = worst.max(mean_error / (3.0 * mean_se));
        worst = worst.max(variance_error / (3.0 * variance_se));
    }
    let _ = record(Measurement::new(
        "md",
        "LJ argon NVT kinetic",
        "L1",
        "canonical mean and variance",
        "max_error_over_3se",
        worst,
        1.0,
    ));
}

#[test]
fn npt_mean_pressure_tracks_the_target() {
    let (calculator, structure, _) = argon_case();
    let run = |pressure_gpa: f64| {
        molecular_dynamics(
            &calculator,
            &structure,
            &MdOptions {
                ensemble: Ensemble::Npt {
                    temperature: 120.0,
                    pressure_gpa,
                    friction: 0.02,
                    barostat_interval: 5,
                    volume_move: 0.02,
                },
                time_step_fs: 1.0,
                steps: 20_000,
                seed: 3,
                initial_temperature: 120.0,
                sample_every: 10,
                trajectory: TrajectoryOptions::default(),
                wrap: false,
            },
        )
        .unwrap()
    };
    let mut worst = 0.0_f64;
    for target in [0.0, 0.5, 1.0] {
        let result = run(target);
        let tail = &result.samples[result.samples.len() / 2..];
        let mean = tail.iter().map(|sample| sample.pressure_gpa).sum::<f64>() / tail.len() as f64;
        let error = (mean - target).abs();
        worst = worst.max(error);
        assert!(
            error < 0.1,
            "NPT target {target} GPa gave mean {mean} GPa (error {error})"
        );
    }
    let _ = record(Measurement::new(
        "md",
        "LJ argon NPT pressure",
        "L1",
        "barostat target pressure",
        "max_pressure_error_gpa",
        worst,
        0.1,
    ));
}
