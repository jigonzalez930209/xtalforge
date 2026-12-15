//! Phonon dispersion against phonopy and the analytic chain (Task 24.7.12).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Error as CoreError, Lattice, Site, Structure, StructureBuilder};
use xtalforge_ff::{
    CM_PER_SQRT_EV_PER_A2_AMU, Calculator, DosOptions, Error as FfError, NeutronWeights,
    PhononOptions, ThermoOptions, inelastic_neutron_dos, phonons, thermochemistry,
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
                            energy += 0.5 * 4.0 * self.epsilon * (inverse12 - inverse6);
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

struct Chain {
    a: f64,
    k: f64,
}

impl Calculator for Chain {
    fn name(&self) -> &'static str {
        "chain"
    }

    fn energy(&self, structure: &Structure) -> Result<f64, FfError> {
        Ok(self.energy_forces(structure)?.0)
    }

    fn energy_forces(&self, structure: &Structure) -> Result<(f64, Vec<[f64; 3]>), FfError> {
        let p1 = structure
            .p1()
            .map_err(|error: CoreError| FfError::InvalidInput(error.to_string()))?;
        let n = p1.atoms.len();
        let period = n as f64 * self.a;
        let mut u = Vec::with_capacity(n);
        for (index, atom) in p1.atoms.iter().enumerate() {
            let x = p1.lattice.to_cart(atom.frac)[0];
            let mut value = x - index as f64 * self.a;
            if value > 0.5 * period {
                value -= period;
            } else if value < -0.5 * period {
                value += period;
            }
            u.push(value);
        }
        let mut energy = 0.0;
        let mut forces = vec![[0.0; 3]; n];
        for i in 0..n {
            let next = (i + 1) % n;
            let previous = (i + n - 1) % n;
            energy += 0.5 * self.k * (u[next] - u[i]).powi(2);
            forces[i][0] = self.k * (u[next] - 2.0 * u[i] + u[previous]);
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

fn relative(actual: f64, expected: f64) -> f64 {
    if expected == 0.0 {
        actual.abs()
    } else {
        ((actual - expected) / expected).abs()
    }
}

fn fcc(nearest: f64) -> Structure {
    let a = nearest * 2f64.sqrt() / 2.0;
    let matrix = [[0.0, a, a], [a, 0.0, a], [a, a, 0.0]];
    StructureBuilder::new("Ar", Lattice::new(matrix).unwrap())
        .site(Site::new("Ar1", "Ar", [0.0, 0.0, 0.0]).unwrap())
        .build()
        .unwrap()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/phonopy_argon.json")).unwrap()
}

fn argon(reference: &ReferenceFile) -> (&serde_json::Value, PeriodicLennardJones, Structure) {
    let case = &reference.cases[0];
    let calculator = PeriodicLennardJones {
        epsilon: case["epsilon"].as_f64().unwrap(),
        sigma: case["sigma"].as_f64().unwrap(),
        cutoff: case["cutoff"].as_f64().unwrap(),
    };
    let structure = fcc(case["nearest"].as_f64().unwrap());
    (case, calculator, structure)
}

#[test]
fn lj_argon_dispersion_matches_phonopy() {
    let reference = fixture();
    let tolerance = reference.tolerance("frequency_cm").unwrap();
    let (case, calculator, structure) = argon(&reference);
    let q_points = case["q_points"]
        .as_array()
        .unwrap()
        .iter()
        .map(|q| {
            [
                q[0].as_f64().unwrap(),
                q[1].as_f64().unwrap(),
                q[2].as_f64().unwrap(),
            ]
        })
        .collect::<Vec<_>>();
    let supercell = case["supercell"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_u64().unwrap() as u32)
        .collect::<Vec<_>>();
    let options = PhononOptions {
        supercell: [supercell[0], supercell[1], supercell[2]],
        q_path: q_points.clone(),
        ..PhononOptions::default()
    };
    let result = phonons(&calculator, &structure, &options).unwrap();
    let mut worst = 0.0_f64;
    for (index, q) in q_points.iter().enumerate() {
        let actual = &result.frequencies[index];
        let expected = case["frequencies"][index].as_array().unwrap();
        assert_eq!(actual.len(), expected.len());
        for (value, expected) in actual.iter().zip(expected) {
            let expected = expected.as_f64().unwrap();
            let error = (value - expected).abs();
            worst = worst.max(error);
            assert!(
                error <= tolerance,
                "q {q:?}: {value} vs {expected} (error {error})"
            );
        }
    }
    let gamma = result.frequencies[0]
        .iter()
        .map(|value| value.abs())
        .fold(0.0_f64, f64::max);
    assert!(gamma < 1e-3, "acoustic sum rule: Gamma {gamma}");
    let _ = record(Measurement::new(
        "phonons",
        "LJ argon 3x3x3",
        "L2",
        "phonopy 4.14.0",
        "max_frequency_error_cm",
        worst,
        tolerance,
    ));
}

#[test]
fn lj_argon_even_supercell_matches_phonopy() {
    let reference = fixture();
    let tolerance = reference.tolerance("frequency_cm").unwrap();
    let (case, calculator, structure) = argon(&reference);
    let even = &case["even_supercell"];
    let supercell = even["supercell"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_u64().unwrap() as u32)
        .collect::<Vec<_>>();
    let q_points = case["q_points"]
        .as_array()
        .unwrap()
        .iter()
        .map(|q| {
            [
                q[0].as_f64().unwrap(),
                q[1].as_f64().unwrap(),
                q[2].as_f64().unwrap(),
            ]
        })
        .collect::<Vec<_>>();
    let result = phonons(
        &calculator,
        &structure,
        &PhononOptions {
            supercell: [supercell[0], supercell[1], supercell[2]],
            q_path: q_points.clone(),
            ..PhononOptions::default()
        },
    )
    .unwrap();
    let mut worst = 0.0_f64;
    for (index, q) in q_points.iter().enumerate() {
        let actual = &result.frequencies[index];
        let expected = even["frequencies"][index].as_array().unwrap();
        assert_eq!(actual.len(), expected.len());
        for (value, expected) in actual.iter().zip(expected) {
            let expected = expected.as_f64().unwrap();
            let error = (value - expected).abs();
            worst = worst.max(error);
            assert!(
                error <= tolerance,
                "q {q:?}: {value} vs {expected} (error {error})"
            );
        }
    }
    let _ = record(Measurement::new(
        "phonons",
        "LJ argon 2x2x2 even supercell",
        "L2",
        "phonopy 4.14.0",
        "max_frequency_error_cm",
        worst,
        tolerance,
    ));
}

#[test]
fn lj_argon_thermal_properties_match_phonopy() {
    let reference = fixture();
    let free_energy_tolerance = reference.tolerance("thermo_relative").unwrap();
    let entropy_tolerance = reference.tolerance("entropy_relative").unwrap();
    let case = &reference.cases[0];
    let mesh = case["mesh_frequencies"].as_array().unwrap();
    let n_q = mesh.len() as f64;
    let frequencies = mesh
        .iter()
        .flat_map(|row| {
            row.as_array()
                .unwrap()
                .iter()
                .map(|value| value.as_f64().unwrap())
        })
        .collect::<Vec<_>>();
    let temperature = case["thermal"]["temperature"].as_f64().unwrap();
    let thermo = thermochemistry(
        &frequencies,
        &ThermoOptions {
            temperature,
            pressure: 1.0,
        },
    )
    .unwrap();
    let free_energy = thermo.helmholtz(temperature) / n_q;
    let entropy = thermo.entropy / n_q;
    let expected_free_energy = case["thermal"]["free_energy_ev"].as_f64().unwrap();
    let expected_entropy = case["thermal"]["entropy_ev_k"].as_f64().unwrap();
    let free_error = relative(free_energy, expected_free_energy);
    let entropy_error = relative(entropy, expected_entropy);
    assert!(
        free_error <= free_energy_tolerance,
        "free energy {free_energy} vs {expected_free_energy} ({free_error})"
    );
    assert!(
        entropy_error <= entropy_tolerance,
        "entropy {entropy} vs {expected_entropy} ({entropy_error})"
    );
    let _ = record(Measurement::new(
        "phonons",
        "LJ argon thermal 4x4x4",
        "L2",
        "phonopy 4.14.0 ThermalProperties",
        "max_relative_error",
        free_error.max(entropy_error),
        entropy_tolerance,
    ));
}

#[test]
fn analytic_chain_dispersion_matches_the_sine_law() {
    let a = 1.0;
    let k = 10.0;
    let lattice = Lattice::new([[a, 0.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 20.0]]).unwrap();
    let structure = StructureBuilder::new("chain", lattice)
        .site(Site::new("C1", "C", [0.0, 0.0, 0.0]).unwrap())
        .build()
        .unwrap();
    let calculator = Chain { a, k };
    let mass = xtalforge_core::elements::mass_of("C").unwrap();
    let mut worst = 0.0_f64;
    for q in [0.0, 0.1, 0.25, 0.5] {
        let options = PhononOptions {
            supercell: [8, 1, 1],
            q_path: vec![[q, 0.0, 0.0]],
            ..PhononOptions::default()
        };
        let result = phonons(&calculator, &structure, &options).unwrap();
        let actual = result.frequencies[0]
            .iter()
            .copied()
            .max_by(|left, right| left.abs().total_cmp(&right.abs()))
            .unwrap();
        let expected =
            (4.0 * k / mass).sqrt() * (std::f64::consts::PI * q).sin() * CM_PER_SQRT_EV_PER_A2_AMU;
        let error = (actual - expected).abs();
        worst = worst.max(error);
        assert!(
            error <= 1e-8,
            "q {q}: {actual} vs {expected} (error {error})"
        );
    }
    let _ = record(Measurement::new(
        "phonons",
        "analytic 1D chain",
        "L1",
        "sqrt(4k/m) sin(pi q)",
        "max_frequency_error_cm",
        worst,
        1e-8,
    ));
}

#[test]
fn lj_argon_neutron_dos_matches_phonopy() {
    let reference = fixture();
    let (case, calculator, structure) = argon(&reference);
    let result = phonons(
        &calculator,
        &structure,
        &PhononOptions {
            supercell: [3, 3, 3],
            q_grid: [4, 4, 4],
            ..PhononOptions::default()
        },
    )
    .unwrap();
    let dos = &case["dos"];
    let options = DosOptions {
        bins: dos["bins"].as_u64().unwrap() as usize,
        sigma: dos["sigma"].as_f64().unwrap(),
        min: Some(dos["min"].as_f64().unwrap()),
        max: Some(dos["max"].as_f64().unwrap()),
    };
    let lengths = vec![1.909e-5; structure.sites().len()];
    let weights = NeutronWeights::from_lengths(lengths).unwrap();
    let inelastic = inelastic_neutron_dos(&structure, &result, &weights, &options).unwrap();
    let mut worst = 0.0_f64;
    for (actual, expected) in inelastic
        .dos
        .density
        .iter()
        .zip(dos["unweighted"].as_array().unwrap())
    {
        let error = (actual - expected.as_f64().unwrap()).abs();
        worst = worst.max(error);
        assert!(error <= 1e-4, "unweighted DOS {actual} vs {expected}");
    }
    for (actual, expected) in inelastic
        .weighted
        .density
        .iter()
        .zip(dos["weighted"].as_array().unwrap())
    {
        let error = (actual - expected.as_f64().unwrap()).abs();
        worst = worst.max(error);
        assert!(error <= 1e-4, "weighted DOS {actual} vs {expected}");
    }
    let _ = record(Measurement::new(
        "phonon_dos_neutron",
        "LJ argon 4x4x4",
        "L2",
        "phonopy 4.14.0",
        "max_absolute_dos_error",
        worst,
        1e-4,
    ));
}
