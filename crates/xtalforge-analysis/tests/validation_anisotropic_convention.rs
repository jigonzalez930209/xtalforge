//! Anisotropic U convention (Tasks 24.5.2 and 24.5.11).
//!
//! The CIF tensor is contracted with reciprocal cell lengths, projected onto
//! the site-symmetry group and rotated (`R U* R^T`) to every P1 image, matching
//! the cctbx convention. The tests freeze each piece on controlled cells.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{PI, TAU};

use xtalforge_analysis::{
    RadiationSource, StructureFactorOptions, structure_factors, xray_form_factor,
};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder, SymOp};

fn compute_factors(structure: &Structure) -> Vec<xtalforge_analysis::StructureFactor> {
    structure_factors(
        structure,
        &StructureFactorOptions {
            radiation: RadiationSource::xray(1.54184).unwrap(),
            two_theta_range: [5.0, 80.0],
            min_amplitude: 0.0,
        },
    )
    .unwrap()
}

fn factor(
    factors: &[xtalforge_analysis::StructureFactor],
    hkl: [i32; 3],
) -> &xtalforge_analysis::StructureFactor {
    factors
        .iter()
        .find(|factor| factor.hkl == hkl)
        .unwrap_or_else(|| panic!("missing {hkl:?}"))
}

#[test]
fn hexagonal_cif_tensor_uses_reciprocal_lengths() {
    let lattice = Lattice::from_parameters(5.0, 5.0, 7.0, 90.0, 90.0, 120.0).unwrap();
    let site = Site::new("Si1", "Si", [0.0, 0.0, 0.0])
        .unwrap()
        .with_u_aniso([0.01, 0.02, 0.03, 0.004, 0.0, 0.0])
        .unwrap();
    let structure = StructureBuilder::new("hex", lattice)
        .site(site)
        .build()
        .unwrap();
    let reflections = compute_factors(&structure);
    let reflection = factor(&reflections, [1, 1, 0]);
    let d = lattice.d_spacing([1.0, 1.0, 0.0]).unwrap();
    let form = xray_form_factor("Si", 1.0 / (2.0 * d)).unwrap();
    // Hexagonal reciprocal cell lengths a* = b* = 1/(a sin gamma), c* = 1/c.
    let a_star = 1.0 / (5.0 * (120.0_f64.to_radians()).sin());
    let exponent = 2.0 * PI * PI * a_star * a_star * (0.01 + 0.02 + 2.0 * 0.004);
    let expected = form * (-exponent).exp();
    let error = ((reflection.amplitude() - expected) / expected).abs();
    assert!(error <= 1e-12, "relative amplitude error {error}");

    // The old reciprocal-metric contraction had cos(gamma*) in the cross term
    // (1/2 for a 120 degree cell) and gives a measurably different amplitude.
    let old_exponent = 2.0 * PI * PI * a_star * a_star * (0.01 + 0.02 + 0.004);
    let old = form * (-old_exponent).exp();
    assert!(((expected - old) / old).abs() > 1e-6);
}

#[test]
fn every_p1_image_rotates_the_anisotropic_tensor() {
    let lattice = Lattice::cubic(5.0).unwrap();
    let rotation = SymOp::new([[0, -1, 0], [1, 0, 0], [0, 0, 1]], [0.0; 3]).unwrap();
    let site = Site::new("Si1", "Si", [0.1, 0.2, 0.3])
        .unwrap()
        .with_u_aniso([0.01, 0.03, 0.02, 0.0, 0.0, 0.0])
        .unwrap();
    let structure = StructureBuilder::new("aniso", lattice)
        .operation(SymOp::identity())
        .operation(rotation)
        .site(site)
        .build()
        .unwrap();
    let reflections = compute_factors(&structure);
    let reflection = factor(&reflections, [2, 0, 0]);
    let d = lattice.d_spacing([2.0, 0.0, 0.0]).unwrap();
    let form = xray_form_factor("Si", 1.0 / (2.0 * d)).unwrap();
    let metric = 1.0 / (5.0 * 5.0);
    let attenuation_first = (-2.0 * PI * PI * 4.0 * metric * 0.01).exp();
    let attenuation_second = (-2.0 * PI * PI * 4.0 * metric * 0.03).exp();
    let phase_first = TAU * 2.0 * 0.1;
    let phase_second = TAU * 2.0 * 0.8;
    let expected_real =
        form * (attenuation_first * phase_first.cos() + attenuation_second * phase_second.cos());
    let expected_imaginary =
        form * (attenuation_first * phase_first.sin() + attenuation_second * phase_second.sin());
    let expected_squared = expected_real * expected_real + expected_imaginary * expected_imaginary;
    let error = ((reflection.amplitude_squared - expected_squared) / expected_squared).abs();
    assert!(error <= 1e-12, "relative amplitude error {error}");

    // Keeping the unrotated tensor on the second image is different.
    let unchanged_real = form * attenuation_first * (phase_first.cos() + phase_second.cos());
    let unchanged_imaginary = form * attenuation_first * (phase_first.sin() + phase_second.sin());
    let unchanged_squared =
        unchanged_real * unchanged_real + unchanged_imaginary * unchanged_imaginary;
    assert!(((expected_squared - unchanged_squared) / unchanged_squared).abs() > 1e-6);

    // as_p1() stores the rotated CIF tensor and reproduces the same factors.
    let expanded = structure.as_p1().unwrap();
    let expanded_factors = compute_factors(&expanded);
    let expanded_reflection = factor(&expanded_factors, [2, 0, 0]);
    let error = ((expanded_reflection.amplitude_squared - reflection.amplitude_squared)
        / reflection.amplitude_squared)
        .abs();
    assert!(error <= 1e-12, "as_p1 amplitude error {error}");
}

#[test]
fn site_symmetry_projection_averages_the_tensor() {
    let lattice = Lattice::cubic(5.0).unwrap();
    let site = Site::new("Si1", "Si", [0.0, 0.0, 0.0])
        .unwrap()
        .with_u_aniso([0.01, 0.03, 0.02, 0.002, 0.0, 0.0])
        .unwrap();
    let mut builder = StructureBuilder::new("special", lattice);
    for rotation in [
        [[1, 0, 0], [0, 1, 0], [0, 0, 1]],
        [[0, -1, 0], [1, 0, 0], [0, 0, 1]],
        [[-1, 0, 0], [0, -1, 0], [0, 0, 1]],
        [[0, 1, 0], [-1, 0, 0], [0, 0, 1]],
    ] {
        builder = builder.operation(SymOp::new(rotation, [0.0; 3]).unwrap());
    }
    let structure = builder.site(site).build().unwrap();
    assert_eq!(structure.p1().unwrap().n_atoms(), 1);
    let reflections = compute_factors(&structure);
    let reflection = factor(&reflections, [1, 0, 0]);
    let form = xray_form_factor("Si", 1.0 / (2.0 * 5.0)).unwrap();
    let metric = 1.0 / 25.0;
    // The fourfold projection averages U11 and U22 to 0.02 and removes U12.
    let expected = form * (-2.0 * PI * PI * metric * 0.02).exp();
    let error = ((reflection.amplitude() - expected) / expected).abs();
    assert!(error <= 1e-12, "relative amplitude error {error}");
    let unprojected = form * (-2.0 * PI * PI * metric * 0.01).exp();
    assert!(((expected - unprojected) / unprojected).abs() > 1e-6);
}
