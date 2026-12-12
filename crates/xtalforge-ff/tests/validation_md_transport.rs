//! LJ argon liquid RDF and diffusion against ASE (Task 24.7.14).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Error as CoreError, RdfOptions, Site, Structure, StructureBuilder};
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
    ReferenceFile::load(repository.join("tests/reference/materials/md_transport.json")).unwrap()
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
    let lattice = xtalforge_core::Lattice::new(matrix).unwrap();
    let mut builder = StructureBuilder::new("Ar27", lattice);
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

fn frame_structure(frame: &xtalforge_ff::TrajectoryFrame) -> Structure {
    let mut builder = StructureBuilder::new("frame", frame.lattice);
    for (index, frac) in frame.positions.as_ref().unwrap().iter().enumerate() {
        builder = builder.site(Site::new(format!("Ar{index}"), "Ar", *frac).unwrap());
    }
    builder.build().unwrap()
}

fn unwrapped(frames: &[xtalforge_ff::TrajectoryFrame]) -> Vec<Vec<[f64; 3]>> {
    let mut result = Vec::with_capacity(frames.len());
    for (index, frame) in frames.iter().enumerate() {
        let cart = frame
            .positions
            .as_ref()
            .unwrap()
            .iter()
            .map(|frac| frame.lattice.to_cart(*frac))
            .collect::<Vec<_>>();
        if index == 0 {
            result.push(cart);
            continue;
        }
        let previous = &result[index - 1];
        let mut next = cart;
        for atom in 0..next.len() {
            let delta = [
                next[atom][0] - previous[atom][0],
                next[atom][1] - previous[atom][1],
                next[atom][2] - previous[atom][2],
            ];
            let mut frac = frame.lattice.to_frac(delta);
            for value in &mut frac {
                *value -= value.round();
            }
            let delta = frame.lattice.to_cart(frac);
            next[atom] = [
                previous[atom][0] + delta[0],
                previous[atom][1] + delta[1],
                previous[atom][2] + delta[2],
            ];
        }
        result.push(next);
    }
    result
}

#[test]
fn rdf_and_diffusion_match_ase() {
    let reference = fixture();
    let rdf_tolerance = reference.tolerance("rdf_absolute").unwrap();
    let diffusion_tolerance = reference.tolerance("diffusion_relative").unwrap();
    let case = &reference.cases[0];
    let calculator = PeriodicLennardJones {
        epsilon: case["epsilon"].as_f64().unwrap(),
        sigma: case["sigma"].as_f64().unwrap(),
        cutoff: case["cutoff"].as_f64().unwrap(),
    };
    let structure = structure(case);
    let options = MdOptions {
        ensemble: Ensemble::NvtLangevin {
            temperature: case["temperature"].as_f64().unwrap(),
            friction: 0.001,
        },
        time_step_fs: case["time_step_fs"].as_f64().unwrap(),
        steps: case["steps"].as_u64().unwrap() as usize,
        seed: 7,
        initial_temperature: case["temperature"].as_f64().unwrap(),
        sample_every: 50,
        trajectory: TrajectoryOptions {
            every: case["frame_every"].as_u64().unwrap() as usize,
            positions: true,
        },
        wrap: false,
    };
    let result = molecular_dynamics(&calculator, &structure, &options).unwrap();
    assert!(!result.cancelled);
    let frames = &result.trajectory.frames;
    assert_eq!(frames.len(), 401);
    let rdf_options = RdfOptions {
        r_max: 5.0,
        bin_width: 0.05,
        smoothing: 0,
    };
    let mut average = vec![0.0; 100];
    for frame in frames {
        let rdf =
            xtalforge_core::radial_distribution(&frame_structure(frame), &rdf_options).unwrap();
        for (slot, value) in average.iter_mut().zip(&rdf.total) {
            *slot += value;
        }
    }
    for value in &mut average {
        *value /= frames.len() as f64;
    }
    let expected = case["g"].as_array().unwrap();
    let mut worst_rdf = 0.0_f64;
    for (actual, expected) in average.iter().zip(expected) {
        let error = (actual - expected.as_f64().unwrap()).abs();
        worst_rdf = worst_rdf.max(error);
        assert!(
            error <= rdf_tolerance,
            "RDF g(r) {actual} vs {expected} (error {error})"
        );
    }

    let positions = unwrapped(frames);
    let lags = case["lags"]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_u64().unwrap() as usize)
        .collect::<Vec<_>>();
    let mut msd = Vec::with_capacity(lags.len());
    for lag in &lags {
        let mut sum = 0.0;
        let mut count = 0.0;
        for start in 0..positions.len() - lag {
            for atom in 0..positions[start].len() {
                let delta = [
                    positions[start + lag][atom][0] - positions[start][atom][0],
                    positions[start + lag][atom][1] - positions[start][atom][1],
                    positions[start + lag][atom][2] - positions[start][atom][2],
                ];
                sum += delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2];
                count += 1.0;
            }
        }
        msd.push(sum / count);
    }
    let times = lags
        .iter()
        .map(|lag| {
            *lag as f64
                * case["frame_every"].as_f64().unwrap()
                * case["time_step_fs"].as_f64().unwrap()
        })
        .collect::<Vec<_>>();
    let selected = times
        .iter()
        .zip(&msd)
        .filter(|(time, _)| **time >= 20.0 * 250.0)
        .collect::<Vec<_>>();
    let mean_time = selected.iter().map(|(time, _)| **time).sum::<f64>() / selected.len() as f64;
    let mean_msd = selected.iter().map(|(_, value)| **value).sum::<f64>() / selected.len() as f64;
    let covariance = selected
        .iter()
        .map(|(time, value)| (**time - mean_time) * (**value - mean_msd))
        .sum::<f64>();
    let variance = selected
        .iter()
        .map(|(time, _)| (**time - mean_time).powi(2))
        .sum::<f64>();
    let diffusion = covariance / variance / 6.0;
    let expected_diffusion = case["diffusion_angstrom2_per_fs"].as_f64().unwrap();
    let diffusion_error = ((diffusion - expected_diffusion) / expected_diffusion).abs();
    assert!(
        diffusion_error <= diffusion_tolerance,
        "diffusion {diffusion} vs {expected_diffusion} ({diffusion_error})"
    );
    let _ = record(Measurement::new(
        "md",
        "LJ argon liquid RDF",
        "L2",
        "ASE 3.29.0 Langevin 100 ps",
        "max_rdf_error",
        worst_rdf,
        rdf_tolerance,
    ));
    let _ = record(Measurement::new(
        "md",
        "LJ argon liquid diffusion",
        "L2",
        "ASE 3.29.0 Langevin 100 ps",
        "relative_diffusion_error",
        diffusion_error,
        diffusion_tolerance,
    ));
}
