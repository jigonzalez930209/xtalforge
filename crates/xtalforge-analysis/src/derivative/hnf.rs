//! Hermite-normal-form supercells, lattice point groups and coordinate expansion.

#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed 3x3 integer kernels

use std::collections::{BTreeMap, BTreeSet};

use xtalforge_core::{Error, Lattice, Site, StructureBuilder};
use xtalforge_symmetry::{SymmetryOptions, detect_symmetry};

/// Largest HNF index accepted by [`hnf_supercells`].
pub const MAX_HNF_INDEX: u32 = 128;

/// Enumerates the HNF supercells of one index in deterministic order.
///
/// The matrices are upper triangular,
///
/// ```text
/// [[a, b, c],
///  [0, d, e],
///  [0, 0, f]]
/// ```
///
/// with `a d f = index`, `0 <= b < d`, `0 <= c < f` and `0 <= e < f`. The
/// order is `(a, d, f, b, c, e)`.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a zero index or one above
/// [`MAX_HNF_INDEX`].
pub fn hnf_supercells(index: u32) -> Result<Vec<[[i32; 3]; 3]>, Error> {
    if index == 0 || index > MAX_HNF_INDEX {
        return Err(Error::InvalidInput(format!(
            "HNF index must be between 1 and {MAX_HNF_INDEX}, got {index}"
        )));
    }
    let mut matrices = Vec::new();
    for a in 1..=index {
        if !index.is_multiple_of(a) {
            continue;
        }
        let rest = index / a;
        for d in 1..=rest {
            if !rest.is_multiple_of(d) {
                continue;
            }
            let f = rest / d;
            for b in 0..d {
                for c in 0..f {
                    for e in 0..f {
                        matrices.push([
                            [a as i32, b as i32, c as i32],
                            [0, d as i32, e as i32],
                            [0, 0, f as i32],
                        ]);
                    }
                }
            }
        }
    }
    matrices.sort_by_key(|matrix| {
        let [[a, b, c], [_, d, e], [_, _, f]] = *matrix;
        (a, d, f, b, c, e)
    });
    Ok(matrices)
}

/// Expands one fractional position into its supercell images.
pub(super) fn supercell_positions(
    original: [f64; 3],
    matrix: [[i32; 3]; 3],
) -> Result<Vec<[f64; 3]>, Error> {
    let integer = matrix.map(|row| row.map(f64::from));
    let inverse = Lattice::new(integer)?.inverse();
    let [[a, _, _], [_, d, _], [_, _, f]] = matrix;
    let [x, y, z] = original;
    let mut positions = Vec::with_capacity((a * d * f) as usize);
    let mut seen = BTreeSet::new();
    for first in 0..a {
        for second in 0..d {
            for third in 0..f {
                let vector = [
                    x + f64::from(first),
                    y + f64::from(second),
                    z + f64::from(third),
                ];
                let frac = Lattice::wrap(multiply_row(vector, inverse));
                let key = position_key(frac);
                if seen.insert(key) {
                    positions.push(frac);
                }
            }
        }
    }
    Ok(positions)
}

/// The integer rotations of a Bravais lattice in the parent fractional basis.
///
/// The returned matrices act on column fractional coordinates (`x' = R x`).
pub(super) fn lattice_point_group(lattice: &Lattice) -> Result<Vec<[[i32; 3]; 3]>, Error> {
    let dummy = StructureBuilder::new("lattice", *lattice)
        .site(Site::new("H0", "H", [0.0, 0.0, 0.0])?)
        .build()?;
    let dataset = detect_symmetry(&dummy, SymmetryOptions::default())?;
    let mut rotations: BTreeSet<[[i32; 3]; 3]> = BTreeSet::new();
    for operation in &dataset.operations {
        rotations.insert(operation.rotation());
    }
    Ok(rotations.into_iter().collect())
}

/// Picks one HNF representative for every superlattice orbit of one index.
pub(super) fn orbit_representatives(
    index: u32,
    rotations: &[[[i32; 3]; 3]],
) -> Result<Vec<[[i32; 3]; 3]>, Error> {
    let matrices = hnf_supercells(index)?;
    let index_of: BTreeMap<[[i32; 3]; 3], usize> = matrices
        .iter()
        .copied()
        .enumerate()
        .map(|(position, matrix)| (matrix, position))
        .collect();
    let mut seen = vec![false; matrices.len()];
    let mut representatives = Vec::new();
    for (position, matrix) in matrices.iter().copied().enumerate() {
        if seen[position] {
            continue;
        }
        seen[position] = true;
        representatives.push(matrix);
        for rotation in rotations {
            let Some(transformed) = rotate_hnf(matrix, *rotation) else {
                continue;
            };
            if let Some(other) = index_of.get(&transformed) {
                seen[*other] = true;
            }
        }
    }
    Ok(representatives)
}

/// Canonical row-Hermite key of a unimodular orbit of one integer matrix.
pub(super) fn canonical_hnf_orbit(
    matrix: [[i32; 3]; 3],
    rotations: &[[[i32; 3]; 3]],
) -> Option<[[i32; 3]; 3]> {
    let reduced = row_hnf(matrix.map(|row| row.map(i64::from)))?;
    let mut best = reduced;
    for rotation in rotations {
        if let Some(transformed) = rotate_hnf(reduced, *rotation)
            && transformed < best
        {
            best = transformed;
        }
    }
    Some(best)
}

pub(super) fn rotate_hnf(matrix: [[i32; 3]; 3], rotation: [[i32; 3]; 3]) -> Option<[[i32; 3]; 3]> {
    let mut product = [[0_i64; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            let mut value = 0_i64;
            for shared in 0..3 {
                // The row action of `x' = R x` is `x' = x R^T`.
                value += i64::from(matrix[row][shared]) * i64::from(rotation[column][shared]);
            }
            product[row][column] = value;
        }
    }
    row_hnf(product)
}

/// Whether a parent-lattice rotation preserves the supercell row lattice.
pub(super) fn preserves_supercell(matrix: [[i32; 3]; 3], rotation: [[i32; 3]; 3]) -> bool {
    let Some(canonical) = row_hnf(matrix.map(|row| row.map(i64::from))) else {
        return false;
    };
    rotate_hnf(matrix, rotation) == Some(canonical)
}

/// Row Hermite normal form with positive diagonal and upper off-diagonal
/// entries reduced modulo the diagonal below them.
pub(super) fn row_hnf(mut matrix: [[i64; 3]; 3]) -> Option<[[i32; 3]; 3]> {
    for column in 0..3 {
        loop {
            let mut pivot: Option<(usize, i64)> = None;
            for row in column..3 {
                let value = matrix[row][column];
                if value != 0 && pivot.is_none_or(|(_, current)| value.abs() < current) {
                    pivot = Some((row, value.abs()));
                }
            }
            let (pivot_row, _) = pivot?;
            if pivot_row != column {
                matrix.swap(column, pivot_row);
            }
            if matrix[column][column] < 0 {
                for value in &mut matrix[column] {
                    *value = -*value;
                }
            }
            let pivot_value = matrix[column][column];
            let mut changed = false;
            for row in (column + 1)..3 {
                let entry = matrix[row][column];
                if entry == 0 {
                    continue;
                }
                let quotient = entry.div_euclid(pivot_value);
                if quotient != 0 {
                    let source = matrix[column];
                    for (target, value) in matrix[row].iter_mut().zip(source) {
                        *target -= quotient * value;
                    }
                }
                if matrix[row][column] != 0 {
                    changed = true;
                }
            }
            if !changed {
                break;
            }
        }
        if matrix[column][column] < 0 {
            for value in &mut matrix[column] {
                *value = -*value;
            }
        }
        let pivot_value = matrix[column][column];
        for row in 0..column {
            let entry = matrix[row][column];
            if entry == 0 {
                continue;
            }
            let quotient = entry.div_euclid(pivot_value);
            if quotient != 0 {
                let source = matrix[column];
                for (target, value) in matrix[row].iter_mut().zip(source) {
                    *target -= quotient * value;
                }
            }
        }
    }
    let mut output = [[0_i32; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            let value = matrix[row][column];
            if value < i64::from(i32::MIN) || value > i64::from(i32::MAX) {
                return None;
            }
            output[row][column] = value as i32;
        }
    }
    if output[0][0] == 0 || output[1][1] == 0 || output[2][2] == 0 {
        return None;
    }
    Some(output)
}

fn position_key(frac: [f64; 3]) -> [i64; 3] {
    frac.map(|value| (value * 1_000_000.0).round() as i64)
}

fn multiply_row(vector: [f64; 3], matrix: [[f64; 3]; 3]) -> [f64; 3] {
    let [x, y, z] = vector;
    let [[a, b, c], [d, e, f], [g, h, i]] = matrix;
    [
        x * a + y * d + z * g,
        x * b + y * e + z * h,
        x * c + y * f + z * i,
    ]
}
