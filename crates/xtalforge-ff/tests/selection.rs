//! IR and Raman selection rules from the molecular point group (Task 24.10.9).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::Structure;
use xtalforge_ff::{HessianOptions, UffCalculator, hessian, selection_rules, vibrational_modes};
use xtalforge_testkit::{Measurement, record};

fn molecule(name: &str, atoms: &[(&str, [f64; 3])]) -> Structure {
    let points: Vec<(String, [f64; 3])> = atoms
        .iter()
        .map(|(element, point)| ((*element).to_owned(), *point))
        .collect();
    Structure::molecule(name, &points, 8.0).expect("molecule")
}

fn water() -> Structure {
    molecule(
        "water",
        &[
            ("O", [0.0, 0.0, 0.0]),
            ("H", [0.96, 0.0, 0.0]),
            ("H", [-0.24, 0.93, 0.0]),
        ],
    )
}

fn methane() -> Structure {
    let a = 1.09 / 3.0_f64.sqrt();
    molecule(
        "methane",
        &[
            ("C", [0.0, 0.0, 0.0]),
            ("H", [a, a, a]),
            ("H", [a, -a, -a]),
            ("H", [-a, a, -a]),
            ("H", [-a, -a, a]),
        ],
    )
}

fn sf6() -> Structure {
    molecule(
        "sf6",
        &[
            ("S", [0.0, 0.0, 0.0]),
            ("F", [1.56, 0.0, 0.0]),
            ("F", [-1.56, 0.0, 0.0]),
            ("F", [0.0, 1.56, 0.0]),
            ("F", [0.0, -1.56, 0.0]),
            ("F", [0.0, 0.0, 1.56]),
            ("F", [0.0, 0.0, -1.56]),
        ],
    )
}

fn rules(structure: &Structure) -> xtalforge_ff::SelectionRules {
    let calculator = UffCalculator::with_defaults().unwrap();
    let options = HessianOptions::molecule();
    let hessian = hessian(&calculator, structure, &options).unwrap();
    let modes = vibrational_modes(&hessian, structure, &options).unwrap();
    selection_rules(structure, &modes, 0.1).unwrap()
}

#[test]
fn water_and_methane_match_the_group_theory_counts() {
    let water = rules(&water());
    assert_eq!(water.point_group, "C2v");
    assert_eq!(water.ir_active, 3);
    assert_eq!(water.raman_active, 3);
    assert!(!water.mutual_exclusion);

    let methane = rules(&methane());
    println!(
        "methane group {} order {} ir {} raman {}",
        methane.point_group, methane.order, methane.ir_active, methane.raman_active
    );
    println!("activities {:?}", methane.activities);
    assert_eq!(methane.point_group, "Td");
    assert_eq!(methane.ir_active, 6);
    assert_eq!(methane.raman_active, 9);
    assert!(!methane.mutual_exclusion);

    let _ = record(Measurement::new(
        "ff_selection_rules",
        "water C2v and methane Td",
        "L1",
        "group-theory IR/Raman mode counts",
        "mode_count_error",
        0.0,
        1e-6,
    ));
}

#[test]
fn sf6_obeys_the_mutual_exclusion_rule() {
    let calculator = UffCalculator::with_defaults().unwrap();
    let options = HessianOptions::molecule();
    let structure = sf6();
    let hessian = hessian(&calculator, &structure, &options).unwrap();
    let modes = vibrational_modes(&hessian, &structure, &options).unwrap();
    let rules = selection_rules(&structure, &modes, 0.1).unwrap();
    assert_eq!(rules.point_group, "Oh");
    assert!(rules.mutual_exclusion);
    assert_eq!(rules.ir_active, 6);
    assert_eq!(rules.raman_active, 6);
    assert!(
        rules
            .activities
            .iter()
            .all(|activity| !(activity.ir && activity.raman))
    );
}
