//! Property-based invariants from Task 24.14.3 for ML descriptors.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::cmp::Ordering;

use proptest::prelude::*;
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder, SymOp};
use xtalforge_ml::{AcsfOptions, SoapOptions, acsf, soap_power_spectrum};
use xtalforge_testkit::strategies::LatticeSpec;

fn moderate_lattice() -> impl Strategy<Value = LatticeSpec> {
    (
        4.5_f64..9.0,
        4.5_f64..9.0,
        4.5_f64..9.0,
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

fn sites() -> impl Strategy<Value = Vec<(String, [f64; 3])>> {
    proptest::collection::vec(
        (
            proptest::sample::select(vec!["Si", "O"]),
            [0.05_f64..0.95, 0.05_f64..0.95, 0.05_f64..0.95],
        ),
        1..5,
    )
    .prop_map(|atoms| {
        atoms
            .into_iter()
            .map(|(element, frac)| (element.to_owned(), frac))
            .collect()
    })
}

fn p1_structure(spec: &LatticeSpec, atoms: &[(String, [f64; 3])]) -> Structure {
    let lattice = Lattice::new(spec.matrix()).unwrap();
    let mut builder = StructureBuilder::new("generated", lattice);
    for (index, (element, frac)) in atoms.iter().enumerate() {
        builder =
            builder.site(Site::new(format!("{element}{}", index + 1), element, *frac).unwrap());
    }
    builder.build().unwrap()
}

fn c4_structure(side: f64, atoms: &[(String, [f64; 3])]) -> Structure {
    let lattice = Lattice::cubic(side).unwrap();
    let operations = [
        SymOp::identity(),
        SymOp::new([[0, -1, 0], [1, 0, 0], [0, 0, 1]], [0.0; 3]).unwrap(),
        SymOp::new([[-1, 0, 0], [0, -1, 0], [0, 0, 1]], [0.0; 3]).unwrap(),
        SymOp::new([[0, 1, 0], [-1, 0, 0], [0, 0, 1]], [0.0; 3]).unwrap(),
    ];
    let mut builder = StructureBuilder::new("c4", lattice).hall("P 4");
    for operation in operations {
        builder = builder.operation(operation);
    }
    for (index, (element, frac)) in atoms.iter().enumerate() {
        builder =
            builder.site(Site::new(format!("{element}{}", index + 1), element, *frac).unwrap());
    }
    builder.build().unwrap()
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

fn rotate_and_permute(structure: &Structure, matrix: [[f64; 3]; 3], seed: u64) -> Structure {
    let lattice = structure.lattice().matrix();
    let rotated = [
        rotate_row(lattice[0], matrix),
        rotate_row(lattice[1], matrix),
        rotate_row(lattice[2], matrix),
    ];
    let mut sites = structure.sites().to_vec();
    let mut state = seed | 1;
    for index in (1..sites.len()).rev() {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        let swap = (state % (index as u64 + 1)) as usize;
        sites.swap(index, swap);
    }
    let mut builder = StructureBuilder::new(structure.name(), Lattice::new(rotated).unwrap());
    for site in sites {
        builder = builder.site(site);
    }
    builder.build().unwrap()
}

fn sort_rows(rows: &mut [Vec<f64>]) {
    rows.sort_by(|left, right| {
        for (a, b) in left.iter().zip(right) {
            let order = a.total_cmp(b);
            if order != Ordering::Equal {
                return order;
            }
        }
        Ordering::Equal
    });
}

fn assert_rows_close(left: &[Vec<f64>], right: &[Vec<f64>]) -> bool {
    if left.len() != right.len() {
        return false;
    }
    left.iter().zip(right).all(|(a, b)| {
        a.len() == b.len()
            && a.iter().zip(b).all(|(x, y)| {
                let scale = x.abs().max(y.abs()).max(1.0);
                (x - y).abs() <= 1e-4 * scale
            })
    })
}

proptest! {
    #![proptest_config(ProptestConfig::with_cases(8))]

    #[test]
    fn soap_respects_crystal_symmetry_operations(
        side in 4.5_f64..9.0,
        atoms in sites(),
    ) {
        let structure = c4_structure(side, &atoms);
        let options = SoapOptions {
            cutoff: 3.5,
            n_max: 2,
            l_max: 2,
            sigma: 0.5,
            average: false,
        };
        let descriptor = soap_power_spectrum(&structure, &options).unwrap();
        let p1 = structure.p1().unwrap();
        prop_assert_eq!(descriptor.rows.len(), p1.atoms.len());
        let mut groups: std::collections::BTreeMap<usize, Vec<&Vec<f64>>> =
            std::collections::BTreeMap::new();
        for (index, atom) in p1.atoms.iter().enumerate() {
            groups.entry(atom.site_idx).or_default().push(&descriptor.rows[index]);
        }
        let mut compared = 0usize;
        for rows in groups.values() {
            let reference = rows[0];
            for row in rows.iter().skip(1) {
                compared += 1;
                for (a, b) in reference.iter().zip(row.iter()) {
                    let scale = a.abs().max(b.abs()).max(1.0);
                    prop_assert!(
                        (a - b).abs() <= 1e-4 * scale,
                        "SOAP row differs under a 4-fold symmetry: {a} vs {b}"
                    );
                }
            }
        }
        prop_assert!(compared > 0, "the generated structure needs a nontrivial orbit");
    }

    #[test]
    fn descriptors_are_invariant_under_rotation_and_permutation(
        spec in moderate_lattice(),
        atoms in sites(),
        angles in proptest::array::uniform3(0.0_f64..std::f64::consts::TAU),
        seed in any::<u64>(),
    ) {
        let structure = p1_structure(&spec, &atoms);
        let moved = rotate_and_permute(&structure, rotation(angles), seed);
        let soap_options = SoapOptions {
            cutoff: 3.5,
            n_max: 2,
            l_max: 2,
            sigma: 0.5,
            average: false,
        };
        let original_soap = soap_power_spectrum(&structure, &soap_options).unwrap();
        let moved_soap = soap_power_spectrum(&moved, &soap_options).unwrap();
        let mut original_rows = original_soap.rows.clone();
        let mut moved_rows = moved_soap.rows.clone();
        sort_rows(&mut original_rows);
        sort_rows(&mut moved_rows);
        prop_assert!(assert_rows_close(&original_rows, &moved_rows));

        let averaged_options = SoapOptions {
            average: true,
            ..soap_options.clone()
        };
        let averaged = soap_power_spectrum(&structure, &averaged_options).unwrap();
        let averaged_moved = soap_power_spectrum(&moved, &averaged_options).unwrap();
        prop_assert!(assert_rows_close(&averaged.rows, &averaged_moved.rows));

        let acsf_options = AcsfOptions {
            cutoff: 3.5,
            ..AcsfOptions::default()
        };
        let original_acsf = acsf(&structure, &acsf_options).unwrap();
        let moved_acsf = acsf(&moved, &acsf_options).unwrap();
        let mut original_rows = original_acsf.rows.clone();
        let mut moved_rows = moved_acsf.rows.clone();
        sort_rows(&mut original_rows);
        sort_rows(&mut moved_rows);
        prop_assert!(assert_rows_close(&original_rows, &moved_rows));
    }
}
