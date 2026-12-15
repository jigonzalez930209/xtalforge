//! Dihedral scan against an analytic torsion potential (Task 24.7.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::{Error as CoreError, Structure};
use xtalforge_ff::{
    Calculator, Error as FfError, Minimizer, OptimizeOptions, RelaxMode, ScanAxis, ScanCoordinate,
    ScanOptions, relaxed_scan,
};
use xtalforge_testkit::{Measurement, record};

const BARRIER: f64 = 0.5;
const PERIOD: f64 = 2.0;

struct TorsionPotential {
    step: f64,
}

impl TorsionPotential {
    fn dihedral_degrees(&self, structure: &Structure) -> f64 {
        let points = structure.cart_sites();
        let [p0, p1, p2, p3] = [points[0], points[1], points[2], points[3]];
        let b0 = subtract(p0, p1);
        let b1 = subtract(p2, p1);
        let b2 = subtract(p3, p2);
        let length = norm(b1);
        let axis = scale(b1, 1.0 / length);
        let v = subtract(b0, scale(axis, dot(b0, axis)));
        let w = subtract(b2, scale(axis, dot(b2, axis)));
        dot(cross(axis, v), w).atan2(dot(v, w)).to_degrees()
    }

    fn value(&self, structure: &Structure) -> f64 {
        let phi = self.dihedral_degrees(structure).to_radians();
        BARRIER * (1.0 - (PERIOD * phi).cos())
    }
}

impl Calculator for TorsionPotential {
    fn name(&self) -> &'static str {
        "analytic-torsion"
    }

    fn energy(&self, structure: &Structure) -> Result<f64, FfError> {
        Ok(self.value(structure))
    }

    fn energy_forces(&self, structure: &Structure) -> Result<(f64, Vec<[f64; 3]>), FfError> {
        let energy = self.value(structure);
        let mut positions = structure.cart_sites();
        let mut forces = vec![[0.0; 3]; positions.len()];
        for atom in 0..positions.len() {
            for axis in 0..3 {
                let original = positions[atom][axis];
                positions[atom][axis] = original + self.step;
                let plus = self.value(&with_positions(structure, &positions)?);
                positions[atom][axis] = original - self.step;
                let minus = self.value(&with_positions(structure, &positions)?);
                positions[atom][axis] = original;
                forces[atom][axis] = -(plus - minus) / (2.0 * self.step);
            }
        }
        Ok((energy, forces))
    }
}

fn subtract(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[0] - second[0],
        first[1] - second[1],
        first[2] - second[2],
    ]
}

fn scale(vector: [f64; 3], factor: f64) -> [f64; 3] {
    [vector[0] * factor, vector[1] * factor, vector[2] * factor]
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

fn cross(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
}

fn norm(vector: [f64; 3]) -> f64 {
    dot(vector, vector).sqrt()
}

fn with_positions(structure: &Structure, positions: &[[f64; 3]]) -> Result<Structure, FfError> {
    let lattice = *structure.lattice();
    let mut builder = xtalforge_core::StructureBuilder::new(structure.name(), lattice);
    for (site, point) in structure.sites().iter().zip(positions) {
        builder = builder.site(
            xtalforge_core::Site::new(site.label(), site.element(), lattice.to_frac(*point))
                .map_err(|error: CoreError| FfError::InvalidInput(error.to_string()))?,
        );
    }
    builder
        .build()
        .map_err(|error: CoreError| FfError::InvalidInput(error.to_string()))
}

fn chain() -> Structure {
    let points: Vec<(String, [f64; 3])> = [
        ("C", [0.0, 0.0, 0.0]),
        ("C", [1.5, 0.0, 0.0]),
        ("C", [2.0, 1.4, 0.0]),
        ("C", [2.5, 1.8, 1.0]),
    ]
    .iter()
    .map(|(element, point)| ((*element).to_owned(), *point))
    .collect();
    Structure::molecule("torsion-chain", &points, 12.0).unwrap()
}

fn analytic(target_degrees: f64) -> f64 {
    BARRIER * (1.0 - (PERIOD * target_degrees.to_radians()).cos())
}

fn options(minimizer: Minimizer) -> ScanOptions {
    ScanOptions {
        optimizer: OptimizeOptions {
            max_steps: 200,
            force_tolerance: 0.005,
            energy_tolerance: 1e-9,
            mode: RelaxMode::P1,
            ..OptimizeOptions::default()
        },
        penalty: 1000.0,
        minimizer,
        ..ScanOptions::default()
    }
}

#[test]
fn dihedral_scan_matches_the_analytic_torsion_curve() {
    let calculator = TorsionPotential { step: 1e-6 };
    let coordinate = ScanCoordinate::torsion(0, 1, 2, 3).unwrap();
    let axis = ScanAxis::new(coordinate, vec![-120.0, -60.0, 0.0, 60.0, 120.0]).unwrap();
    let mut worst_angle = 0.0_f64;
    let mut worst_energy = 0.0_f64;
    for minimizer in [Minimizer::Lbfgs, Minimizer::Fire] {
        let result = relaxed_scan(&calculator, &chain(), &axis, &options(minimizer)).unwrap();
        assert_eq!(result.points.len(), axis.values.len());
        for point in &result.points {
            let angle_error = point.deviation();
            let independent = calculator.dihedral_degrees(&point.structure);
            let analytic = analytic(point.target);
            let energy_error = (point.energy - analytic).abs();
            worst_angle = worst_angle.max(angle_error);
            worst_energy = worst_energy.max(energy_error);
            assert!(
                angle_error <= 0.05,
                "{minimizer:?}: target {} reached {} (error {angle_error})",
                point.target,
                point.achieved
            );
            assert!(
                energy_error <= 1e-4,
                "{minimizer:?}: target {} energy {} vs {analytic} (error {energy_error})",
                point.target,
                point.energy
            );
            let sine_diff = (independent.to_radians() - point.achieved.to_radians()).sin();
            assert!(
                sine_diff.abs() <= 1e-3,
                "{minimizer:?}: independent dihedral {independent} vs {}",
                point.achieved
            );
        }
        let minimum = result.minimum().unwrap();
        assert!(minimum.target.abs() < 1e-9, "minimum at {}", minimum.target);
        assert!(
            minimum.energy.abs() < 1e-6,
            "minimum energy {}",
            minimum.energy
        );
    }
    let _ = record(Measurement::new(
        "ff optimize",
        "analytic torsion dihedral scan",
        "L1",
        "V(phi) = 0.5 (1 - cos(2 phi))",
        "max_angle_error_degree",
        worst_angle,
        0.05,
    ));
    let _ = record(Measurement::new(
        "ff optimize",
        "analytic torsion dihedral scan",
        "L1",
        "V(phi) = 0.5 (1 - cos(2 phi))",
        "max_energy_error_ev",
        worst_energy,
        1e-4,
    ));
}
