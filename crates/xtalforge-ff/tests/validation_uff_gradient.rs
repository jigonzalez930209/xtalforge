//! UFF forces against central finite differences (Task 24.7.1, L0).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::Path;
use xtalforge_core::Structure;
use xtalforge_ff::{CalculatorOptions, UffModel};
use xtalforge_io::read_structure;
use xtalforge_testkit::{Measurement, record};

const STEP: f64 = 1e-4;
const TOLERANCE: f64 = 2e-4;

fn molecule(name: &str, atoms: &[(&str, [f64; 3])]) -> Structure {
    let points: Vec<(String, [f64; 3])> = atoms
        .iter()
        .map(|(element, point)| ((*element).to_owned(), *point))
        .collect();
    Structure::molecule(name, &points, 8.0).unwrap()
}

fn cases() -> Vec<(String, Structure)> {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("corpus").is_dir())
        .unwrap();
    let mut cases = vec![
        (
            "methane".to_owned(),
            molecule(
                "methane",
                &[
                    ("C", [0.0, 0.0, 0.0]),
                    ("H", [0.629, 0.629, 0.629]),
                    ("H", [-0.629, -0.629, 0.629]),
                    ("H", [-0.629, 0.629, -0.629]),
                    ("H", [0.629, -0.629, -0.629]),
                ],
            ),
        ),
        (
            "water".to_owned(),
            molecule(
                "water",
                &[
                    ("O", [0.0, 0.0, 0.117]),
                    ("H", [0.0, 0.757, -0.469]),
                    ("H", [0.0, -0.757, -0.469]),
                ],
            ),
        ),
    ];
    for (name, path) in [
        ("diamond", "tests/corpus/simple/diamond.cif"),
        ("nacl", "tests/corpus/simple/NaCl.cif"),
    ] {
        let text = std::fs::read_to_string(root.join(path)).unwrap();
        cases.push((name.to_owned(), read_structure(&text, "cif").unwrap()));
    }
    cases
}

#[test]
fn forces_are_the_negative_energy_gradient() {
    let mut worst = 0.0_f64;
    for (name, structure) in cases() {
        let model = UffModel::build(&structure, CalculatorOptions::default()).unwrap();
        let positions = model.positions().to_vec();
        let (_, forces) = model.energy_forces_at(&positions).unwrap();
        assert_eq!(forces.len(), positions.len());
        let mut case_worst = 0.0_f64;
        for atom in 0..positions.len() {
            for axis in 0..3 {
                let mut plus = positions.clone();
                let mut minus = positions.clone();
                plus[atom][axis] += STEP;
                minus[atom][axis] -= STEP;
                let high = model.energy_at(&plus).unwrap();
                let low = model.energy_at(&minus).unwrap();
                let numeric = -(high - low) / (2.0 * STEP);
                let difference = (numeric - forces[atom][axis]).abs();
                case_worst = case_worst.max(difference);
            }
        }
        worst = worst.max(case_worst);
        let _ = record(Measurement::new(
            "ff_energy",
            name.clone(),
            "L0",
            "central finite differences",
            "max_force_gradient",
            case_worst,
            TOLERANCE,
        ));
        assert!(
            case_worst <= TOLERANCE,
            "{name}: force/gradient mismatch {case_worst:.3e}"
        );
    }
    assert!(worst <= TOLERANCE);
}

#[test]
fn forces_are_deterministic_and_the_sequential_path_agrees() {
    for (name, structure) in cases() {
        let model = UffModel::build(&structure, CalculatorOptions::default()).unwrap();
        let (energy, forces) = model.energy_forces().unwrap();
        let (energy_again, forces_again) = model.energy_forces().unwrap();
        assert_eq!(energy, energy_again);
        assert_eq!(forces, forces_again);
        let (sequential_energy, sequential) = model.energy_forces_sequential().unwrap();
        assert_eq!(energy, sequential_energy);
        assert_eq!(forces, sequential);
        assert!(energy.is_finite(), "{name}: energy not finite");
    }
}
