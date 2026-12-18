//! Rietveld synthetic-truth validation (Task 24.5.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_analysis::{
    PxrdOptions, RefineOptions, RefinedPhase, RietveldOptions, calculate_pxrd, refine_phase,
};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_io::xy::PatternPoint;

fn silicon(u_iso: f64, a: f64) -> Structure {
    StructureBuilder::new("Si", Lattice::cubic(a).unwrap())
        .site(
            Site::new("Si1", "Si", [0.0, 0.0, 0.0])
                .unwrap()
                .with_u_iso(u_iso)
                .unwrap(),
        )
        .build()
        .unwrap()
}

fn two_atom(position: [f64; 3]) -> Structure {
    StructureBuilder::new("two", Lattice::cubic(5.0).unwrap())
        .site(Site::new("Si1", "Si", [0.0, 0.0, 0.0]).unwrap())
        .site(Site::new("Si2", "Si", position).unwrap())
        .build()
        .unwrap()
}

fn observed_from(structure: &Structure, scale: f64, background: f64) -> Vec<PatternPoint> {
    calculate_pxrd(structure, &PxrdOptions::default())
        .unwrap()
        .points
        .iter()
        .map(|point| PatternPoint {
            two_theta: point.two_theta,
            intensity: scale * point.intensity + background,
            uncertainty: None,
        })
        .collect()
}

fn parameter(result: &RefinedPhase, name: &str) -> f64 {
    result
        .parameters
        .iter()
        .find(|(key, _)| key == name)
        .map(|(_, value)| *value)
        .unwrap_or_else(|| panic!("missing parameter {name}: {:?}", result.parameters))
}

fn esd(result: &RefinedPhase, name: &str) -> f64 {
    result
        .parameter_esds
        .iter()
        .find(|(key, _)| key == name)
        .map(|(_, value)| *value)
        .unwrap_or_else(|| panic!("missing esd {name}: {:?}", result.parameter_esds))
}

#[test]
fn synthetic_truth_recovers_cell_adp_scale_and_background() {
    let truth = silicon(0.01, 5.43);
    let start = silicon(0.005, 5.48);
    let observed = observed_from(&truth, 2.5, 7.0);
    let result = refine_phase(
        &start,
        &observed,
        &RietveldOptions::default(),
        &RefineOptions {
            refine_cell: true,
            refine_adps: true,
            ..RefineOptions::default()
        },
    )
    .unwrap();
    assert!(result.converged);
    assert!(result.rwp < 0.05, "Rwp {}", result.rwp);
    let a = parameter(&result, "cell.0");
    let a_esd = esd(&result, "cell.0");
    assert!(a_esd > 0.0, "no cell esd");
    assert!(
        (a - 5.43).abs() <= 3.0 * a_esd,
        "a {a} vs 5.43, 3 esd {}",
        3.0 * a_esd
    );
    let u = parameter(&result, "adp_scale");
    let u_esd = esd(&result, "adp_scale");
    assert!(u_esd > 0.0, "no ADP esd");
    assert!(
        (u - 2.0).abs() <= 3.0 * u_esd,
        "ADP scale {u} vs 2.0, 3 esd {}",
        3.0 * u_esd
    );
    assert!((parameter(&result, "scale") - 2.5).abs() < 1e-6);
    assert!((parameter(&result, "background_0") - 7.0).abs() < 1e-6);
}

#[test]
fn synthetic_truth_recovers_a_displaced_coordinate() {
    let truth = two_atom([0.30, 0.20, 0.10]);
    let start = two_atom([0.33, 0.20, 0.10]);
    let observed = observed_from(&truth, 1.0, 0.0);
    let result = refine_phase(
        &start,
        &observed,
        &RietveldOptions::default(),
        &RefineOptions {
            refine_positions: true,
            ..RefineOptions::default()
        },
    )
    .unwrap();
    assert!(result.rwp < 0.05, "Rwp {}", result.rwp);
    let coordinate = parameter(&result, "Si2.d0");
    let coordinate_esd = esd(&result, "Si2.d0");
    assert!(coordinate_esd > 0.0, "no coordinate esd");
    assert!(
        (coordinate - 0.30).abs() <= 3.0 * coordinate_esd,
        "coordinate {coordinate} vs 0.30, 3 esd {}",
        3.0 * coordinate_esd
    );
}
