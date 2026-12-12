//! Automatic pipeline validation (Task 24.5.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_analysis::{
    AutomaticOptions, LatticeSystem, PxrdOptions, Radiation, calculate_pxrd, run_automatic,
};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_io::xy::PatternPoint;

fn tetragonal() -> Structure {
    StructureBuilder::new(
        "TiO2",
        Lattice::new([[4.5937, 0.0, 0.0], [0.0, 4.5937, 0.0], [0.0, 0.0, 2.9587]]).unwrap(),
    )
    .site(Site::new("Ti1", "Ti", [0.0, 0.0, 0.0]).unwrap())
    .site(Site::new("O1", "O", [0.3, 0.3, 0.0]).unwrap())
    .build()
    .unwrap()
}

fn pattern(structure: &Structure) -> Vec<PatternPoint> {
    calculate_pxrd(
        structure,
        &PxrdOptions {
            radiation: Radiation::CuKa,
            two_theta_range: [10.0, 70.0],
            step: 0.01,
            fwhm: 0.05,
        },
    )
    .unwrap()
    .points
    .iter()
    .map(|point| PatternPoint {
        two_theta: point.two_theta,
        intensity: point.intensity,
        uncertainty: None,
    })
    .collect()
}

#[test]
fn automatic_run_recovers_a_tetragonal_cell() {
    let structure = tetragonal();
    let observed = pattern(&structure);
    let result = run_automatic(&structure, &observed, &AutomaticOptions::default()).unwrap();
    assert_eq!(
        result.steps,
        vec![
            "peaks",
            "index",
            "leading_cells",
            "le_bail",
            "pawley",
            "rietveld"
        ]
    );
    let index = result.index.expect("an indexed cell");
    assert_eq!(index.system, LatticeSystem::Tetragonal);
    assert!((index.cell.a - 4.5937).abs() < 0.05);
    assert!((index.cell.c - 2.9587).abs() < 0.05);
    assert!(
        result
            .leading_cells
            .iter()
            .any(|row| row.index.system == LatticeSystem::Tetragonal)
    );
    assert!(result.lebail.is_some());
    assert!(result.pawley.is_some());
    assert!(result.phase.is_some());
    let phase = result.phase.unwrap();
    assert!(phase.rwp.is_finite() && phase.rwp >= 0.0);
}
