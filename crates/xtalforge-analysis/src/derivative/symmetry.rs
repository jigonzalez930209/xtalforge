//! Supercell symmetry operations derived from the parent point group.

#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed 3x3 kernels

use xtalforge_core::{Error, Lattice, Site, StructureBuilder, SymOp};
use xtalforge_symmetry::{SymmetryOptions, detect_symmetry};

use super::Parent;
use super::hnf::{preserves_supercell, supercell_positions};

const POSITION_TOLERANCE: f64 = 1e-3;

pub(super) struct Operation {
    pub(super) perm: Vec<usize>,
    pub(super) rotation: [[i32; 3]; 3],
    pub(super) translation: [f64; 3],
}

pub(super) fn parent_operations(parent: &Parent) -> Result<Vec<SymOp>, Error> {
    let mut builder = StructureBuilder::new("derivative_parent", parent.lattice);
    for (index, block) in parent.blocks.iter().enumerate() {
        builder = builder.site(Site::new(format!("H{index}"), "H", block.frac)?);
    }
    let dummy = builder.build()?;
    let dataset = detect_symmetry(&dummy, SymmetryOptions::default())?;
    Ok(dataset.operations)
}

pub(super) fn supercell_operations(
    lattice: &Lattice,
    matrix: [[i32; 3]; 3],
    parent_ops: &[SymOp],
    positions: &[[f64; 3]],
) -> Result<Vec<Operation>, Error> {
    let matrix_f = matrix.map(|row| row.map(f64::from));
    let inverse = Lattice::new(matrix_f)?.inverse();
    let tmat = transpose(inverse);
    let t_inverse = transpose(matrix_f);
    let shifts = supercell_positions([0.0; 3], matrix)?;
    let mut operations = Vec::new();
    for parent_op in parent_ops {
        let rotation = parent_op.rotation();
        if !preserves_supercell(matrix, rotation) {
            continue;
        }
        let rotation_f = rotation.map(|row| row.map(f64::from));
        let product = multiply3(multiply3(tmat, rotation_f), t_inverse);
        let mut super_rotation = [[0_i32; 3]; 3];
        for row in 0..3 {
            for column in 0..3 {
                let value = product[row][column];
                let rounded = value.round();
                if (value - rounded).abs() > 1e-5 {
                    return Err(Error::Symmetry(
                        "lattice rotation is not integral in the supercell basis".to_owned(),
                    ));
                }
                super_rotation[row][column] = rounded as i32;
            }
        }
        let base = apply3(tmat, parent_op.translation());
        for shift in &shifts {
            let translation = [base[0] + shift[0], base[1] + shift[1], base[2] + shift[2]];
            let operation = SymOp::new(super_rotation, translation)?;
            let perm = operation_permutation(lattice, positions, &operation)?;
            operations.push(Operation {
                perm,
                rotation: super_rotation,
                translation: operation.translation(),
            });
        }
    }
    if operations.is_empty() {
        return Err(Error::Symmetry(
            "no symmetry operation preserves the supercell lattice".to_owned(),
        ));
    }
    Ok(operations)
}

fn transpose(matrix: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut output = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            output[row][column] = matrix[column][row];
        }
    }
    output
}

fn multiply3(left: [[f64; 3]; 3], right: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut output = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            let mut value = 0.0;
            for shared in 0..3 {
                value += left[row][shared] * right[shared][column];
            }
            output[row][column] = value;
        }
    }
    output
}

fn apply3(matrix: [[f64; 3]; 3], vector: [f64; 3]) -> [f64; 3] {
    let mut output = [0.0; 3];
    for row in 0..3 {
        output[row] =
            matrix[row][0] * vector[0] + matrix[row][1] * vector[1] + matrix[row][2] * vector[2];
    }
    output
}

fn operation_permutation(
    lattice: &Lattice,
    positions: &[[f64; 3]],
    operation: &SymOp,
) -> Result<Vec<usize>, Error> {
    let mut perm = Vec::with_capacity(positions.len());
    for position in positions {
        let transformed = operation.apply(*position);
        let mut best = None;
        let mut best_distance = f64::INFINITY;
        for (index, candidate) in positions.iter().enumerate() {
            let mut delta = [0.0; 3];
            for axis in 0..3 {
                let difference = transformed[axis] - candidate[axis];
                delta[axis] = difference - difference.round();
            }
            let cart = lattice.to_cart(delta);
            let distance = cart[0] * cart[0] + cart[1] * cart[1] + cart[2] * cart[2];
            if distance < best_distance {
                best_distance = distance;
                best = Some(index);
            }
        }
        let Some(index) = best else {
            return Err(Error::Symmetry(
                "symmetry operation produced no site image".to_owned(),
            ));
        };
        if best_distance > POSITION_TOLERANCE * POSITION_TOLERANCE {
            return Err(Error::Symmetry(
                "symmetry operation does not map the supercell sites onto themselves".to_owned(),
            ));
        }
        perm.push(index);
    }
    let mut seen = vec![false; positions.len()];
    for target in &perm {
        if seen[*target] {
            return Err(Error::Symmetry(
                "symmetry operation is not a site permutation".to_owned(),
            ));
        }
        seen[*target] = true;
    }
    Ok(perm)
}
