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
