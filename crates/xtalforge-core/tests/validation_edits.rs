//! Deformation, scaling and rattle contracts (Task 24.4.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::edits::RattleOptions;
use xtalforge_core::{
    Lattice, Site, Structure, StructureBuilder, deform, rattle, scale_to_density, scale_to_volume,
};
use xtalforge_testkit::{Measurement, record};

fn silicon() -> Structure {
    StructureBuilder::new("Si", Lattice::cubic(5.430941).unwrap())
        .site(Site::new("Si1", "Si", [0.0, 0.0, 0.0]).unwrap())
        .site(Site::new("Si2", "Si", [0.25, 0.25, 0.25]).unwrap())
        .build()
        .unwrap()
}

fn multiply(left: [[f64; 3]; 3], right: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut result = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            for k in 0..3 {
                result[row][column] += left[row][k] * right[k][column];
            }
        }
    }
    result
}

#[test]
fn deform_applies_the_exact_lattice_gradient() {
    let structure = silicon();
    let gradient = [[1.02, 0.01, 0.0], [0.0, 1.03, 0.0], [0.0, 0.0, 1.01]];
    let deformed = deform(&structure, gradient).unwrap();
    let expected = multiply(structure.lattice().matrix(), gradient);
    let actual = deformed.lattice().matrix();
    let mut worst = 0.0_f64;
    for row in 0..3 {
        for column in 0..3 {
            worst = worst.max((actual[row][column] - expected[row][column]).abs());
        }
    }
    let _ = record(Measurement::new(
        "deform",
        "Si",
        "L0",
        "x' = F x",
        "max_lattice_A",
        worst,
        1e-12,
    ));
    assert!(worst <= 1e-12);
}

#[test]
fn volume_and_density_modes_reach_their_targets() {
    let structure = silicon();
    let target_volume = structure.lattice().volume() * 1.5;
    let scaled = scale_to_volume(&structure, target_volume).unwrap();
    let volume_error = ((scaled.lattice().volume() - target_volume) / target_volume).abs();
    let target_density = 3.0;
    let dense = scale_to_density(&structure, target_density).unwrap();
    let density_error = ((dense.density().unwrap() - target_density) / target_density).abs();
    let _ = record(Measurement::new(
        "deform",
        "Si",
        "L0",
        "target volume",
        "volume_relative",
        volume_error,
        1e-12,
    ));
    let _ = record(Measurement::new(
        "deform",
        "Si",
        "L0",
        "target density",
        "density_relative",
        density_error,
        1e-12,
    ));
    assert!(volume_error <= 1e-12);
    assert!(density_error <= 1e-12);
}

#[test]
fn rattle_is_deterministic_and_reports_its_own_statistics() {
    let structure = silicon();
    let options = RattleOptions {
        amplitude: 0.05,
        seed: 7,
        ..RattleOptions::default()
    };
    let first = rattle(&structure, &options).unwrap();
    let second = rattle(&structure, &options).unwrap();
    assert_eq!(first.structure, second.structure);
    assert_eq!(first.max_displacement, second.max_displacement);
    assert!(first.rms_displacement <= first.max_displacement);
    assert_eq!(first.n_atoms, 2);
    let p1 = structure.p1().unwrap();
    let rattled = first.structure.p1().unwrap();
    let mut sum = 0.0;
    for (index, atom) in rattled.atoms.iter().enumerate() {
        let distance = p1.lattice.distance(atom.frac, p1.atoms[index].frac);
        sum += distance * distance;
    }
    let rms = (sum / rattled.n_atoms() as f64).sqrt();
    let _ = record(Measurement::new(
        "rattle",
        "Si",
        "L0",
        "reported RMS",
        "rms_absolute_A",
        (rms - first.rms_displacement).abs(),
        1e-12,
    ));
    assert!((rms - first.rms_displacement).abs() <= 1e-12);
}

#[test]
fn rattle_rms_matches_the_requested_sigma_over_ten_thousand_atoms() {
    let mut builder = StructureBuilder::new("cubic", Lattice::cubic(20.0).unwrap());
    for x in 0..22 {
        for y in 0..22 {
            for z in 0..22 {
                let frac = [
                    f64::from(x) / 22.0,
                    f64::from(y) / 22.0,
                    f64::from(z) / 22.0,
                ];
                builder = builder.site(Site::new(format!("Si{x}-{y}-{z}"), "Si", frac).unwrap());
            }
        }
    }
    let structure = builder.build().unwrap();
    let amplitude = 0.02;
    let report = rattle(
        &structure,
        &RattleOptions {
            amplitude,
            seed: 11,
            ..RattleOptions::default()
        },
    )
    .unwrap();
    let standard_error = amplitude / (2.0 * report.n_atoms as f64).sqrt();
    let error = (report.rms_displacement - amplitude).abs();
    let _ = record(Measurement::new(
        "rattle",
        "10,648-atom cubic cell",
        "L1",
        "requested sigma",
        "rms_error_A",
        error,
        3.0 * standard_error,
    ));
    assert!(report.n_atoms >= 10_000);
    assert!(
        error <= 3.0 * standard_error,
        "rms {} vs sigma {amplitude}, error {error}, 3 SE {}",
        report.rms_displacement,
        3.0 * standard_error
    );
}

/// Abramowitz and Stegun 7.1.26, maximum absolute error 1.5e-7.
fn erf(value: f64) -> f64 {
    let sign = if value < 0.0 { -1.0 } else { 1.0 };
    let x = value.abs();
    let t = 1.0 / (1.0 + 0.327_591_1 * x);
    let poly = 0.254_829_592
        + t * (-0.284_496_736 + t * (1.421_413_741 + t * (-1.453_152_027 + t * 1.061_405_429)));
    sign * (1.0 - poly * t * (-x * x).exp())
}

#[test]
fn rattle_radial_distribution_is_half_normal() {
    let mut builder = StructureBuilder::new("cubic", Lattice::cubic(20.0).unwrap());
    for x in 0..22 {
        for y in 0..22 {
            for z in 0..22 {
                let frac = [
                    f64::from(x) / 22.0,
                    f64::from(y) / 22.0,
                    f64::from(z) / 22.0,
                ];
                builder = builder.site(Site::new(format!("Si{x}-{y}-{z}"), "Si", frac).unwrap());
            }
        }
    }
    let structure = builder.build().unwrap();
    let sigma = 0.02;
    let report = rattle(
        &structure,
        &RattleOptions {
            amplitude: sigma,
            seed: 23,
            ..RattleOptions::default()
        },
    )
    .unwrap();
    let p1 = structure.p1().unwrap();
    let rattled = report.structure.p1().unwrap();
    let mut bin_counts = Vec::new();
    // Fixed thresholds in units of sigma partition the radial magnitude.
    let thresholds = [0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0];
    let mut counts = vec![0_usize; thresholds.len() + 1];
    for (index, atom) in rattled.atoms.iter().enumerate() {
        let distance = p1.lattice.distance(atom.frac, p1.atoms[index].frac);
        let slot = thresholds
            .iter()
            .position(|threshold| distance <= threshold * sigma)
            .unwrap_or(thresholds.len());
        counts[slot] += 1;
    }
    let total = report.n_atoms as f64;
    let mut worst = 0.0_f64;
    let mut cumulative_observed = 0.0;
    for (slot, threshold) in thresholds.iter().enumerate() {
        cumulative_observed += counts[slot] as f64;
        let expected = erf(threshold / std::f64::consts::SQRT_2);
        let probability = cumulative_observed / total;
        let standard_error = (expected * (1.0 - expected) / total).sqrt();
        let deviation = (probability - expected).abs();
        let z = if standard_error > 0.0 {
            deviation / standard_error
        } else {
            0.0
        };
        worst = worst.max(z);
        bin_counts.push(counts[slot]);
    }
    let _ = record(Measurement::new(
        "rattle",
        "10,648-atom cubic cell",
        "L1",
        "half-normal radial CDF",
        "max_z",
        worst,
        3.0,
    ));
    assert_eq!(bin_counts.len(), thresholds.len());
    assert!(worst <= 3.0, "maximum half-normal CDF z-score {worst}");
}
