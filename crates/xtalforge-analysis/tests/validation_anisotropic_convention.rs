//! Anisotropic U convention (Task 24.5.11).
//!
//! The chosen convention is that the CIF `U_ij` tensor is already expressed in
//! the frame of every P1 image, matching the cctbx and gemmi expansions. The
//! test freezes that behaviour with a controlled two-image cell.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::PI;

use xtalforge_analysis::{
    RadiationSource, StructureFactorOptions, structure_factors, xray_form_factor,
};
use xtalforge_core::{Lattice, Site, StructureBuilder, SymOp};

#[test]
fn every_p1_image_uses_the_stored_anisotropic_tensor() {
    let lattice = Lattice::cubic(5.0).unwrap();
    let site = Site::new("Si1", "Si", [0.0, 0.0, 0.0])
        .unwrap()
        .with_u_aniso([0.1, 0.2, 0.3, 0.0, 0.0, 0.0])
        .unwrap();
    let structure = StructureBuilder::new("aniso", lattice)
        .operation(SymOp::new([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [0.0; 3]).unwrap())
        .operation(SymOp::new([[0, -1, 0], [1, 0, 0], [0, 0, 1]], [0.5, 0.0, 0.0]).unwrap())
        .site(site)
        .build()
        .unwrap();
    let factors = structure_factors(
        &structure,
        &StructureFactorOptions {
            radiation: RadiationSource::xray(1.54184).unwrap(),
            two_theta_range: [5.0, 80.0],
            min_amplitude: 0.0,
        },
    )
    .unwrap();
    let factor = factors
        .iter()
        .find(|factor| factor.hkl == [2, 0, 0])
        .unwrap();
    let s = 1.0 / (2.0 * 2.5);
    let form = xray_form_factor("Si", s).unwrap();
    let metric = 1.0 / (5.0 * 5.0);
    let attenuation = (-2.0 * PI * PI * 4.0 * metric * 0.1).exp();
    let expected = form * 2.0 * attenuation;
    let error = ((factor.amplitude() - expected) / expected).abs();
    assert!(error <= 1e-12, "relative amplitude error {error}");

    // The rotated-tensor value would be different; the convention is explicit.
    let rotated = (-2.0 * PI * PI * 4.0 * metric * 0.2).exp();
    let rotated_expected = form * (attenuation + rotated);
    assert!((expected - rotated_expected).abs() > 1e-6);
}
