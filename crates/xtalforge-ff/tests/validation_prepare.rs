//! Preparation pipeline against its individual steps (Task 24.7.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_build::{HydrogenOptions, add_hydrogens};
use xtalforge_core::Structure;
use xtalforge_ff::{
    HessianOptions, PrepareOptions, UffCalculator, fire, hessian, prepare, qeq_charges,
    vibrational_modes,
};
use xtalforge_testkit::{Measurement, record};

fn lone_oxygen() -> Structure {
    Structure::molecule("water", &[("O".to_owned(), [0.0, 0.0, 0.0])], 10.0).unwrap()
}

#[test]
fn prepare_matches_the_individual_steps() {
    let calculator = UffCalculator::with_defaults().unwrap();
    let input = lone_oxygen();
    let options = PrepareOptions {
        hydrogens: true,
        minimize: true,
        charges: true,
        ewald: false,
        vibrations: true,
        merge_duplicates: false,
        order_disorder: false,
        remove_solvent: false,
        check_close_contacts: false,
        check_charge_balance: false,
        ..PrepareOptions::default()
    };
    let report = prepare(&calculator, &input, &options).unwrap();
    assert_eq!(
        report
            .steps
            .iter()
            .map(|step| step.name.as_str())
            .collect::<Vec<_>>(),
        [
            "duplicates",
            "disorder",
            "solvent",
            "hydrogens",
            "minimize",
            "charges",
            "ewald",
            "vibrations",
            "close_contacts",
            "charge_balance",
        ]
    );
    assert!(report.steps[3].done && report.steps[4].done && report.steps[5].done);
    assert!(report.steps[7].done);
    assert!(!report.steps[6].done && !report.steps[8].done && !report.steps[9].done);

    let filled = add_hydrogens(&input, &HydrogenOptions::default()).unwrap();
    let minimized = fire(&calculator, &filled, &options.optimize).unwrap();
    let working = minimized.apply_to(&filled).unwrap();
    let charges = qeq_charges(&working, &options.charge_options).unwrap();
    let charged = charges.apply_to(&working).unwrap();
    let hessian_options = HessianOptions::default();
    let matrix = hessian(&calculator, &charged, &hessian_options).unwrap();
    let modes = vibrational_modes(&matrix, &charged, &hessian_options).unwrap();

    assert_eq!(report.structure.sites().len(), charged.sites().len());
    let mut worst = 0.0_f64;
    for (actual, expected) in report.structure.sites().iter().zip(charged.sites()) {
        assert_eq!(actual.element(), expected.element());
        for axis in 0..3 {
            let error = (actual.frac()[axis] - expected.frac()[axis]).abs();
            worst = worst.max(error);
            assert!(
                error < 1e-12,
                "site {} axis {axis}: {error}",
                actual.label()
            );
        }
    }
    let optimized = report.optimized.as_ref().unwrap();
    assert_eq!(optimized.steps, minimized.steps);
    assert!((optimized.energy - minimized.energy).abs() < 1e-12);
    assert!((report.total_charge - charges.total).abs() < 1e-12);
    assert_eq!(report.frequencies, modes.frequencies);
    let _ = record(Measurement::new(
        "prepare",
        "water from a lone oxygen",
        "L0",
        "individual pipeline steps",
        "max_site_fraction_error",
        worst,
        1e-12,
    ));
}
