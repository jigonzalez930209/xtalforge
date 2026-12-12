//! Le Bail and Pawley synthetic-truth validation (Task 24.5.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{LN_2, PI};

use xtalforge_analysis::{
    LebailOptions, PawleyOptions, ProfileKind, PxrdOptions, Radiation, calculate_pxrd, le_bail,
    pawley_refine,
};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_io::xy::PatternPoint;

const FWHM: f64 = 0.1;
const ZERO: f64 = 0.03;

fn caesium_chloride() -> Structure {
    StructureBuilder::new("CsCl", Lattice::cubic(4.0).unwrap())
        .site(Site::new("Cs1", "Cs", [0.0, 0.0, 0.0]).unwrap())
        .site(Site::new("Cl1", "Cl", [0.5, 0.5, 0.5]).unwrap())
        .build()
        .unwrap()
}

fn synthetic(structure: &Structure, zero: f64) -> Vec<PatternPoint> {
    let range = [10.0, 70.0];
    let pattern = calculate_pxrd(
        structure,
        &PxrdOptions {
            radiation: Radiation::CuKa,
            two_theta_range: range,
            step: 0.02,
            fwhm: FWHM,
        },
    )
    .unwrap();
    let normalisation = 2.0 / FWHM * (LN_2 / PI).sqrt();
    let count = ((range[1] - range[0]) / 0.02).floor() as usize + 1;
    let mut points = Vec::with_capacity(count);
    let mut seed = 0x1234_5678_u64;
    for index in 0..count {
        let two_theta = range[0] + index as f64 * 0.02;
        let mut intensity = 4.0 + 0.05 * (two_theta - range[0]);
        for reflection in &pattern.reflections {
            let offset = two_theta - (reflection.two_theta + zero);
            let scaled = offset / FWHM;
            intensity +=
                reflection.intensity * normalisation * (-4.0 * LN_2 * scaled * scaled).exp();
        }
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let noise = ((seed >> 33) as f64 / (1u64 << 31) as f64 - 0.5) * 0.02;
        points.push(PatternPoint {
            two_theta,
            intensity: (intensity + noise).max(0.0),
            uncertainty: None,
        });
    }
    points
}

#[test]
fn pawley_cell_and_zero_shift_are_within_three_esd() {
    let structure = caesium_chloride();
    let observed = synthetic(&structure, ZERO);
    let options = PawleyOptions {
        kind: ProfileKind::Gaussian,
        fwhm: FWHM,
        background_order: 2,
        refine_cell: true,
        refine_zero: true,
        ..PawleyOptions::default()
    };
    let result = pawley_refine(&structure, &observed, &options).unwrap();
    assert!(result.converged);
    assert!(result.rwp < 0.05, "Rwp {}", result.rwp);
    assert!(result.cell_esds[0] > 0.0);
    assert!(result.zero_shift_esd > 0.0);
    let cell_error = (result.cell[0] - 4.0).abs();
    assert!(
        cell_error <= 3.0 * result.cell_esds[0],
        "a error {cell_error}, 3 esd {}",
        3.0 * result.cell_esds[0]
    );
    let zero_error = (result.zero_shift - ZERO).abs();
    assert!(
        zero_error <= 3.0 * result.zero_shift_esd,
        "zero error {zero_error}, 3 esd {}",
        3.0 * result.zero_shift_esd
    );
}

#[test]
fn le_bail_extracts_the_synthetic_intensities_with_esds() {
    let structure = caesium_chloride();
    let observed = synthetic(&structure, 0.0);
    let result = le_bail(
        &structure,
        &observed,
        &LebailOptions {
            kind: ProfileKind::Gaussian,
            fwhm: FWHM,
            ..LebailOptions::default()
        },
    )
    .unwrap();
    assert!(result.rwp < 0.05, "Rwp {}", result.rwp);
    assert!(!result.intensities.is_empty());
    assert_eq!(result.intensities.len(), result.intensity_esds.len());
    assert!(
        result
            .intensity_esds
            .iter()
            .all(|esd| esd.is_finite() && *esd > 0.0)
    );
    let reference = calculate_pxrd(
        &structure,
        &PxrdOptions {
            radiation: Radiation::CuKa,
            two_theta_range: [10.0, 70.0],
            step: 0.02,
            fwhm: FWHM,
        },
    )
    .unwrap();
    let scale = result
        .intensities
        .iter()
        .zip(reference.reflections.iter())
        .map(|(found, expected)| found / expected.intensity.max(1e-9))
        .fold(0.0_f64, f64::max);
    let mut worst = 0.0_f64;
    for (index, (found, expected)) in result
        .intensities
        .iter()
        .zip(reference.reflections.iter())
        .enumerate()
    {
        let target = expected.intensity * scale;
        let error = (found - target).abs();
        let combined = 3.0 * result.intensity_esds[index].max(target.abs() * 0.02);
        worst = worst.max(error / combined.max(1e-12));
        assert!(
            error <= combined,
            "reflection {index}: {found} vs {target}, error {error}, 3 esd {combined}"
        );
    }
    assert!(worst <= 1.0);
}
