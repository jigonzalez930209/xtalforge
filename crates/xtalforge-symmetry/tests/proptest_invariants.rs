//! Property-based invariants from Task 24.14.3 for symmetry, reduction and
//! the asymmetric-unit workflow.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use proptest::prelude::*;
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_symmetry::{
    Reduction, SymmetryOptions, asymmetrize, detect_symmetry, reduce_lattice, standardize, to_p1,
};
use xtalforge_testkit::strategies::{AtomSpec, LatticeSpec, StructureSpec};
use xtalforge_testkit::structure::{
    PeriodicAtom, PeriodicStructure, StructureTolerance, compare_structures,
};

#[derive(Debug, Clone)]
enum BaseCase {
    Generated(StructureSpec),
    Crystal(usize),
}

fn moderate_lattice() -> impl Strategy<Value = LatticeSpec> {
    (
        3.0_f64..10.0,
        3.0_f64..10.0,
        3.0_f64..10.0,
        60.0_f64..120.0,
        60.0_f64..120.0,
        60.0_f64..120.0,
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

fn moderate_structure() -> impl Strategy<Value = StructureSpec> {
    (
        moderate_lattice(),
        proptest::collection::vec(
            (
                proptest::sample::select(vec!["Si", "O", "Na", "Cl", "C"]),
                [0.0_f64..1.0, 0.0_f64..1.0, 0.0_f64..1.0],
            ),
            1..9,
        ),
    )
        .prop_map(|(lattice, atoms)| StructureSpec {
            lattice,
            atoms: atoms
                .into_iter()
                .map(|(element, frac)| AtomSpec {
                    element: element.to_owned(),
                    frac,
                })
                .collect(),
        })
}

fn base_case() -> impl Strategy<Value = BaseCase> {
    prop_oneof![
        3 => moderate_structure().prop_map(BaseCase::Generated),
        1 => (0usize..2).prop_map(BaseCase::Crystal),
    ]
}

fn build_generated(spec: &StructureSpec) -> Structure {
    let lattice = Lattice::new(spec.lattice.matrix()).unwrap();
    let mut builder = StructureBuilder::new("generated", lattice);
    for (index, atom) in spec.atoms.iter().enumerate() {
        builder = builder.site(
            Site::new(
                format!("{}@{index}", atom.element),
                &atom.element,
                atom.frac,
            )
            .unwrap(),
        );
    }
    builder.build().unwrap()
}

fn fixed_crystal(kind: usize) -> Structure {
    if kind == 0 {
        let lattice = Lattice::cubic(5.64).unwrap();
        let sodium = [
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
        ];
        let chlorine = [
            [0.5, 0.0, 0.0],
            [0.0, 0.5, 0.0],
            [0.0, 0.0, 0.5],
            [0.5, 0.5, 0.5],
        ];
        let mut builder = StructureBuilder::new("NaCl", lattice);
        for (index, frac) in sodium.iter().enumerate() {
            builder = builder.site(Site::new(format!("Na{}", index + 1), "Na", *frac).unwrap());
        }
        for (index, frac) in chlorine.iter().enumerate() {
            builder = builder.site(Site::new(format!("Cl{}", index + 1), "Cl", *frac).unwrap());
        }
        builder.build().unwrap()
    } else {
        let lattice = Lattice::cubic(3.567).unwrap();
        let positions = [
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
            [0.25, 0.25, 0.25],
            [0.25, 0.75, 0.75],
            [0.75, 0.25, 0.75],
            [0.75, 0.75, 0.25],
        ];
        let mut builder = StructureBuilder::new("diamond", lattice);
        for (index, frac) in positions.iter().enumerate() {
            builder = builder.site(Site::new(format!("C{}", index + 1), "C", *frac).unwrap());
        }
        builder.build().unwrap()
    }
}

fn build_base(case: &BaseCase) -> Structure {
    match case {
        BaseCase::Generated(spec) => build_generated(spec),
        BaseCase::Crystal(kind) => fixed_crystal(*kind),
    }
}

fn multiply(left: [[f64; 3]; 3], right: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut result = [[0.0; 3]; 3];
    for (row, slot) in result.iter_mut().enumerate() {
        for (column, entry) in slot.iter_mut().enumerate() {
            *entry = (0..3).map(|k| left[row][k] * right[k][column]).sum();
        }
    }
    result
}

fn rotation(angles: [f64; 3]) -> [[f64; 3]; 3] {
    let [x, y, z] = angles;
    let (sx, cx) = x.sin_cos();
    let (sy, cy) = y.sin_cos();
    let (sz, cz) = z.sin_cos();
    let rx = [[1.0, 0.0, 0.0], [0.0, cx, -sx], [0.0, sx, cx]];
    let ry = [[cy, 0.0, sy], [0.0, 1.0, 0.0], [-sy, 0.0, cy]];
    let rz = [[cz, -sz, 0.0], [sz, cz, 0.0], [0.0, 0.0, 1.0]];
    multiply(rz, multiply(ry, rx))
}

fn rotate_row(row: [f64; 3], matrix: [[f64; 3]; 3]) -> [f64; 3] {
    [
        row[0] * matrix[0][0] + row[1] * matrix[1][0] + row[2] * matrix[2][0],
        row[0] * matrix[0][1] + row[1] * matrix[1][1] + row[2] * matrix[2][1],
        row[0] * matrix[0][2] + row[1] * matrix[1][2] + row[2] * matrix[2][2],
    ]
}

fn shuffle<T>(items: &mut [T], mut seed: u64) {
    seed |= 1;
    for index in (1..items.len()).rev() {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        let swap = (seed % (index as u64 + 1)) as usize;
        items.swap(index, swap);
    }
}

fn transformed(
    structure: &Structure,
    rotation_matrix: [[f64; 3]; 3],
    translation: [f64; 3],
    seed: u64,
) -> Structure {
    let matrix = structure.lattice().matrix();
    let rotated = [
        rotate_row(matrix[0], rotation_matrix),
        rotate_row(matrix[1], rotation_matrix),
        rotate_row(matrix[2], rotation_matrix),
    ];
    let lattice = Lattice::new(rotated).unwrap();
    let mut sites = structure
        .sites()
        .iter()
        .map(|site| {
            site.clone()
                .with_frac(Lattice::wrap([
                    site.frac()[0] + translation[0],
                    site.frac()[1] + translation[1],
                    site.frac()[2] + translation[2],
                ]))
                .unwrap()
        })
        .collect::<Vec<_>>();
    shuffle(&mut sites, seed);
    let mut builder = StructureBuilder::new(structure.name(), lattice);
    for site in sites {
        builder = builder.site(site);
    }
    builder.build().unwrap()
}

fn periodic(structure: &Structure) -> PeriodicStructure {
    let p1 = structure.p1().unwrap();
    PeriodicStructure::new(
        p1.lattice.matrix(),
        p1.atoms
            .iter()
            .map(|atom| PeriodicAtom::new(atom.element.clone(), atom.frac))
            .collect(),
    )
    .unwrap()
}

fn options() -> SymmetryOptions {
    SymmetryOptions {
        symprec: 1e-3,
        ..SymmetryOptions::default()
    }
}

fn sorted_parameters(lattice: &Lattice) -> [f64; 6] {
    let parameters = lattice.parameters();
    let mut lengths = [parameters[0], parameters[1], parameters[2]];
    let mut angles = [parameters[3], parameters[4], parameters[5]];
    lengths.sort_by(f64::total_cmp);
    angles.sort_by(f64::total_cmp);
    [
        lengths[0], lengths[1], lengths[2], angles[0], angles[1], angles[2],
    ]
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(24))]

    #[test]
    fn symmetry_detection_is_invariant_under_rotation_translation_and_permutation(
        case in base_case(),
        angles in proptest::array::uniform3(0.0_f64..std::f64::consts::TAU),
        translation in proptest::array::uniform3(0.0_f64..1.0),
        seed in any::<u64>(),
    ) {
        let base = build_base(&case);
        let moved = transformed(&base, rotation(angles), translation, seed);
        let expected = detect_symmetry(&base, options()).unwrap();
        let actual = detect_symmetry(&moved, options()).unwrap();
        prop_assert_eq!(actual.number, expected.number);
        prop_assert_eq!(actual.hm_symbol.trim(), expected.hm_symbol.trim());
        prop_assert_eq!(actual.point_group.trim(), expected.point_group.trim());
        prop_assert_eq!(actual.operations.len(), expected.operations.len());
        prop_assert_eq!(actual.orbits.len(), expected.orbits.len());
    }

    #[test]
    fn standardize_is_idempotent(case in base_case()) {
        let structure = build_base(&case);
        let first = standardize(&structure, options()).unwrap();
        let second = standardize(&first.structure, options()).unwrap();
        prop_assert_eq!(second.dataset.number, first.dataset.number);
        prop_assert_eq!(second.dataset.hall_number, first.dataset.hall_number);
        let tolerance = StructureTolerance {
            lattice: 1e-4,
            position: 1e-3,
        };
        let comparison = compare_structures(
            &periodic(&first.structure),
            &periodic(&second.structure),
            &tolerance,
        );
        prop_assert!(comparison.is_ok(), "standardize differed: {:?}", comparison.err());
    }

    #[test]
    fn asymmetrize_then_to_p1_restores_the_crystal(case in base_case()) {
        let structure = build_base(&case);
        let reduced = asymmetrize(&structure, options()).unwrap();
        let expanded = to_p1(&reduced).unwrap();
        let tolerance = StructureTolerance {
            lattice: 1e-5,
            position: 1e-3,
        };
        let comparison =
            compare_structures(&periodic(&structure), &periodic(&expanded), &tolerance);
        prop_assert!(comparison.is_ok(), "asymmetric round trip differed: {:?}", comparison.err());
    }

    #[test]
    fn niggli_reduction_is_idempotent(spec in moderate_lattice()) {
        let lattice = Lattice::new(spec.matrix()).unwrap();
        let (first, _) = reduce_lattice(&lattice, Reduction::Niggli).unwrap();
        let (second, _) = reduce_lattice(&first, Reduction::Niggli).unwrap();
        let left = sorted_parameters(&first);
        let right = sorted_parameters(&second);
        for (a, b) in left.iter().zip(right) {
            prop_assert!((a - b).abs() <= 1e-6, "{left:?} vs {right:?}");
        }
        let scale = first.volume().abs().max(1.0);
        prop_assert!((first.volume() - second.volume()).abs() / scale <= 1e-9);
    }
}
