//! Variable-cell optimization under pressure (Task 24.7.11).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_ff::{Calculator, CellFreedom, OptimizeOptions, RelaxMode, UffCalculator, fire};
use xtalforge_testkit::{Measurement, record};

fn silicon() -> Structure {
    let lattice = Lattice::cubic(5.430941).unwrap();
    let mut builder = StructureBuilder::new("Si", lattice);
    for (index, frac) in [
        [0.0, 0.0, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
        [0.25, 0.25, 0.25],
        [0.25, 0.75, 0.75],
        [0.75, 0.25, 0.75],
        [0.75, 0.75, 0.25],
    ]
    .iter()
    .enumerate()
    {
        builder = builder.site(Site::new(format!("Si{index}"), "Si", *frac).unwrap());
    }
    builder.build().unwrap()
}

#[test]
fn variable_cell_relaxation_reaches_stress_minus_pressure() {
    let calculator = UffCalculator::with_defaults().unwrap();
    let structure = silicon();
    let pressure = 1.0;
    let result = fire(
        &calculator,
        &structure,
        &OptimizeOptions {
            max_steps: 10000,
            force_tolerance: 1e-3,
            energy_tolerance: 1e-10,
            cell: true,
            fixed_atoms: Vec::new(),
            mode: RelaxMode::P1,
            max_step: 0.1,
            cell_freedom: CellFreedom::lengths_only(),
            pressure_gpa: pressure,
            ..OptimizeOptions::default()
        },
    )
    .unwrap();
    assert!(result.converged);
    let stress = calculator.stress(&result.structure).unwrap().unwrap();
    let mut worst = 0.0_f64;
    for (row, values) in stress.iter().enumerate() {
        for (column, value) in values.iter().enumerate() {
            let expected = if row == column { -pressure } else { 0.0 };
            worst = worst.max((value - expected).abs());
        }
    }
    let angles = result.structure.lattice().parameters();
    assert!((angles[3] - 90.0).abs() < 1e-6);
    assert!((angles[4] - 90.0).abs() < 1e-6);
    assert!((angles[5] - 90.0).abs() < 1e-6);
    let _ = record(Measurement::new(
        "ff_optimize",
        "Si under 1 GPa",
        "L0",
        "stress = -P I",
        "max_stress_error_GPa",
        worst,
        0.01,
    ));
    assert!(worst <= 0.01, "stress error {worst}");
}

#[test]
fn cell_freedom_none_is_rejected() {
    let calculator = UffCalculator::with_defaults().unwrap();
    let error = fire(
        &calculator,
        &silicon(),
        &OptimizeOptions {
            cell: true,
            cell_freedom: CellFreedom::none(),
            ..OptimizeOptions::default()
        },
    )
    .unwrap_err();
    assert!(error.to_string().contains("every cell quantity is held"));
}
