//! Lennard-Jones cluster optimization against ASE (Task 24.7.4/24.7.11).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Error as CoreError, Structure};
use xtalforge_ff::{Calculator, Error as FfError, OptimizeOptions, RelaxMode, fire, lbfgs};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

struct LennardJones {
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
                let inverse = 1.0 / distance;
                let inverse6 = inverse.powi(6);
                let inverse12 = inverse6 * inverse6;
                let shift = 4.0 * ((1.0 / self.cutoff).powi(12) - (1.0 / self.cutoff).powi(6));
                energy += 4.0 * (inverse12 - inverse6) - shift;
                let magnitude = (48.0 * inverse12 - 24.0 * inverse6) / (distance * distance);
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

fn pair_distances(structure: &Structure) -> Vec<f64> {
    let p1 = structure.p1().unwrap();
    let points = p1
        .atoms
        .iter()
        .map(|atom| p1.lattice.to_cart(atom.frac))
        .collect::<Vec<_>>();
    let mut distances = Vec::new();
    for i in 0..points.len() {
        for j in (i + 1)..points.len() {
            distances.push(
                ((points[i][0] - points[j][0]).powi(2)
                    + (points[i][1] - points[j][1]).powi(2)
                    + (points[i][2] - points[j][2]).powi(2))
                .sqrt(),
            );
        }
    }
    distances.sort_by(f64::total_cmp);
    distances
}

#[test]
fn fire_and_lbfgs_reach_the_ase_lj_minima() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/lj_clusters.json")).unwrap();
    let energy_tolerance = reference.tolerance("energy_absolute").unwrap();
    let distance_tolerance = reference.tolerance("distance_absolute").unwrap();
    let calculator = LennardJones { cutoff: 3.0 };
    let options = OptimizeOptions {
        max_steps: 20000,
        force_tolerance: 1e-4,
        energy_tolerance: 1e-10,
        cell: false,
        fixed_atoms: Vec::new(),
        mode: RelaxMode::P1,
        max_step: 0.2,
        ..OptimizeOptions::default()
    };
    let mut worst_energy = 0.0_f64;
    let mut worst_distance = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let start = structure(name, &case["start"]);
        let expected_energy = case["fire_energy"].as_f64().unwrap();
        let expected_distances = case["fire_pair_distances"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect::<Vec<_>>();
        let fire_result = fire(&calculator, &start, &options).unwrap();
        let lbfgs_result = lbfgs(&calculator, &start, &options).unwrap();
        assert!(
            fire_result.converged && lbfgs_result.converged,
            "{name}: optimizer did not converge"
        );
        let energy_error = (fire_result.energy - expected_energy).abs();
        worst_energy = worst_energy.max(energy_error);
        assert!(
            energy_error <= energy_tolerance,
            "{name}: FIRE energy {} vs {expected_energy}",
            fire_result.energy
        );
        let distances = pair_distances(&fire_result.structure);
        assert_eq!(distances.len(), expected_distances.len());
        for (actual, expected) in distances.iter().zip(&expected_distances) {
            let error = (actual - expected).abs();
            worst_distance = worst_distance.max(error);
            assert!(
                error <= distance_tolerance,
                "{name}: FIRE distance {actual} vs {expected}"
            );
        }
        // L-BFGS may follow a different path, but it must not end above the
        // FIRE minimum. For LJ38 ASE BFGS reaches a deeper local minimum than
        // both FIRE implementations, which is a path difference, not an error.
        assert!(
            lbfgs_result.energy <= expected_energy + energy_tolerance,
            "{name}: L-BFGS energy {} above the FIRE minimum {expected_energy}",
            lbfgs_result.energy
        );
    }
    let _ = record(Measurement::new(
        "lj_clusters",
        "LJ13 and LJ38",
        "L2",
        "ASE 3.29.0 FIRE",
        "max_energy_error_ev",
        worst_energy,
        energy_tolerance,
    ));
    let _ = record(Measurement::new(
        "lj_clusters",
        "LJ13 and LJ38",
        "L2",
        "ASE 3.29.0 FIRE",
        "max_pair_distance_error_A",
        worst_distance,
        distance_tolerance,
    ));
}
