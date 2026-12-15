//! Property-based invariants from Task 24.14.3 for force fields.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use xtalforge_core::{Lattice, Site, StructureBuilder};
use xtalforge_ff::charges::{EwaldOptions, ewald_energy_forces};
use xtalforge_ff::{CalculatorOptions, UffModel};
use xtalforge_testkit::strategies::LatticeSpec;

fn minimum_distance(side: f64, fracs: &[[f64; 3]]) -> f64 {
    let lattice = Lattice::cubic(side).unwrap();
    let mut best = f64::INFINITY;
    for i in 0..fracs.len() {
        for j in (i + 1)..fracs.len() {
            let distance = lattice.distance(fracs[i], fracs[j]);
            if distance < best {
                best = distance;
            }
        }
    }
    best
}

fn moderate_lattice(min: f64, max: f64) -> impl Strategy<Value = LatticeSpec> {
    (
        min..max,
        min..max,
        min..max,
        70.0_f64..110.0,
        70.0_f64..110.0,
        70.0_f64..110.0,
    )
        .prop_filter("non-degenerate cell", |(_, _, _, alpha, beta, gamma)| {
            let (ca, cb, cg) = (
                alpha.to_radians().cos(),
                beta.to_radians().cos(),
                gamma.to_radians().cos(),
            );
            1.0 - ca * ca - cb * cb - cg * cg + 2.0 * ca * cb * cg > 0.2
        })
        .prop_map(|(a, b, c, alpha, beta, gamma)| LatticeSpec {
            parameters: [a, b, c, alpha, beta, gamma],
        })
}

fn argon_cluster() -> impl Strategy<Value = (f64, Vec<[f64; 3]>)> {
    let atoms = proptest::collection::vec([0.05_f64..0.95, 0.05_f64..0.95, 0.05_f64..0.95], 2..4);
    (8.0_f64..12.0, atoms).prop_filter("separated argon atoms", |(side, fracs)| {
        minimum_distance(*side, fracs) >= 3.4
    })
}

fn ewald_case() -> impl Strategy<Value = (LatticeSpec, f64, Vec<[f64; 3]>)> {
    (
        moderate_lattice(5.0, 9.0),
        0.2_f64..1.5,
        proptest::collection::vec([0.1_f64..0.9, 0.1_f64..0.9, 0.1_f64..0.9], 2..=4),
    )
        .prop_filter("separated atoms", |(lattice, _, fracs)| {
            let lattice = Lattice::new(lattice.matrix()).unwrap();
            for i in 0..fracs.len() {
                for j in (i + 1)..fracs.len() {
                    if lattice.distance(fracs[i], fracs[j]) < 1.0 {
                        return false;
                    }
                }
            }
            true
        })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(12))]

    #[test]
    fn forces_are_the_negative_energy_gradient((side, fracs) in argon_cluster()) {
        let lattice = Lattice::cubic(side).unwrap();
        let mut builder = StructureBuilder::new("argon", lattice);
        for (index, frac) in fracs.iter().enumerate() {
            builder = builder.site(
                Site::new(format!("Ar{}", index + 1), "Ar", *frac).unwrap(),
            );
        }
        let structure = builder.build().unwrap();
        let options = CalculatorOptions {
            vdw_cutoff: 8.0,
            ..CalculatorOptions::default()
        };
        let model = UffModel::build(&structure, options).unwrap();
        let positions = model.positions().to_vec();
        let (_, forces) = model.energy_forces_at(&positions).unwrap();
        prop_assert_eq!(forces.len(), positions.len());
        let step = 1e-4;
        for atom in 0..positions.len() {
            for axis in 0..3 {
                let mut plus = positions.clone();
                let mut minus = positions.clone();
                plus[atom][axis] += step;
                minus[atom][axis] -= step;
                let high = model.energy_at(&plus).unwrap();
                let low = model.energy_at(&minus).unwrap();
                prop_assert!(high.is_finite() && low.is_finite());
                let numeric = -(high - low) / (2.0 * step);
                prop_assert!(
                    (numeric - forces[atom][axis]).abs() <= 2e-4,
                    "atom {atom} axis {axis}: analytic {} numeric {numeric}",
                    forces[atom][axis]
                );
            }
        }
    }

    #[test]
    fn ewald_energy_is_independent_of_the_split(
        (spec, charge, fracs) in ewald_case(),
    ) {
        let lattice = Lattice::new(spec.matrix()).unwrap();
        let mut builder = StructureBuilder::new("ewald", lattice);
        for (index, frac) in fracs.iter().enumerate() {
            let element = if index % 2 == 0 { "Na" } else { "Cl" };
            builder = builder.site(
                Site::new(format!("{}{}", element, index + 1), element, *frac).unwrap(),
            );
        }
        let structure = builder.build().unwrap();
        let charges = (0..fracs.len())
            .map(|index| if index % 2 == 0 { charge } else { -charge })
            .collect::<Vec<_>>();
        let first = ewald_energy_forces(
            &structure,
            &charges,
            &EwaldOptions {
                cutoff: 5.0,
                accuracy: 1e-8,
                dielectric: 1.0,
            },
        )
        .unwrap()
        .energy;
        let second = ewald_energy_forces(
            &structure,
            &charges,
            &EwaldOptions {
                cutoff: 8.0,
                accuracy: 1e-8,
                dielectric: 1.0,
            },
        )
        .unwrap()
        .energy;
        prop_assert!((first - second).abs() <= 1e-4, "{first} vs {second}");
    }

    #[test]
    fn supercell_energy_is_extensive(
        side in 4.0_f64..7.0,
        frac in [0.0_f64..1.0, 0.0_f64..1.0, 0.0_f64..1.0],
        repeats in (1u32..=2, 1u32..=2, 1u32..=2),
    ) {
        let (na, nb, nc) = repeats;
        prop_assume!(na * nb * nc > 1);
        let lattice = Lattice::cubic(side).unwrap();
        let structure = StructureBuilder::new("argon", lattice)
            .site(Site::new("Ar1", "Ar", frac).unwrap())
            .build()
            .unwrap();
        let options = CalculatorOptions {
            vdw_cutoff: 8.0,
            ..CalculatorOptions::default()
        };
        let cell_energy = UffModel::build(&structure, options.clone()).unwrap().energy().unwrap();
        let supercell = structure.supercell(na, nb, nc).unwrap();
        let super_energy = UffModel::build(&supercell, options).unwrap().energy().unwrap();
        let scale = f64::from(na * nb * nc);
        let difference = (super_energy - scale * cell_energy).abs();
        prop_assert!(
            difference <= 1e-8 * cell_energy.abs().max(1.0),
            "supercell {super_energy} vs {scale} * {cell_energy}"
        );
    }
}
