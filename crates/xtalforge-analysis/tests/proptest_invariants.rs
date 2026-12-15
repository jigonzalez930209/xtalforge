//! Property-based invariants from Task 24.14.3 for powder diffraction.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use xtalforge_analysis::{PxrdOptions, Radiation, calculate_pxrd};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_symmetry::{SpaceGroup, change_setting};

fn pnma_structure(parameters: [f64; 3], sites: &[(&str, [f64; 3])]) -> Structure {
    let lattice = Lattice::from_parameters(
        parameters[0],
        parameters[1],
        parameters[2],
        90.0,
        90.0,
        90.0,
    )
    .unwrap();
    let group = SpaceGroup::from_hall_number(292).unwrap();
    let mut builder = StructureBuilder::new("pnma", lattice).hall(group.hall_symbol.clone());
    for operation in &group.operations {
        builder = builder.operation(*operation);
    }
    for (index, (element, frac)) in sites.iter().enumerate() {
        builder =
            builder.site(Site::new(format!("{element}{}", index + 1), element, *frac).unwrap());
    }
    builder.build().unwrap()
}

fn positions(structure: &Structure, options: &PxrdOptions) -> Vec<f64> {
    calculate_pxrd(structure, options)
        .unwrap()
        .reflections
        .iter()
        .map(|reflection| reflection.two_theta)
        .collect()
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(8))]

    #[test]
    fn pxrd_positions_are_invariant_under_setting_changes(
        parameters in (
            5.0_f64..6.0,
            6.5_f64..7.5,
            8.0_f64..9.0,
        ),
        site_a in [0.05_f64..0.95, 0.05_f64..0.95, 0.05_f64..0.95],
        site_b in [0.05_f64..0.95, 0.05_f64..0.95, 0.05_f64..0.95],
        target in proptest::sample::select(vec![293u32, 294, 295, 296, 297]),
    ) {
        let structure =
            pnma_structure([parameters.0, parameters.1, parameters.2], &[("Si", site_a), ("O", site_b)]);
        let changed = change_setting(&structure, target).unwrap().structure;
        let options = PxrdOptions {
            radiation: Radiation::CuKa,
            two_theta_range: [10.0, 60.0],
            step: 0.05,
            fwhm: 0.1,
        };
        let mut original = positions(&structure, &options);
        let mut moved = positions(&changed, &options);
        prop_assert!(!original.is_empty());
        prop_assert_eq!(original.len(), moved.len());
        original.sort_by(f64::total_cmp);
        moved.sort_by(f64::total_cmp);
        for (left, right) in original.iter().zip(&moved) {
            prop_assert!(
                (left - right).abs() <= 1e-4,
                "reflection position {left} vs {right} for Hall {target}"
            );
        }
    }
}
