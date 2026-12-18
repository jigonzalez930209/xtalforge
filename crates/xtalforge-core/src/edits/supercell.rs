//! The supercell closest to a cube for a target cell count.

use crate::{Error, Structure};

/// The supercell that is closest to a cube for a target cell count.
#[derive(Debug, Clone, PartialEq)]
pub struct SupercellChoice {
    /// Integer transformation matrix; rows are new vectors in old units.
    pub matrix: [[f64; 3]; 3],
    /// The transformed structure.
    pub structure: Structure,
    /// Determinant of the matrix (number of original cells).
    pub cells: u32,
    /// Shape score; lower is closer to a cube.
    pub score: f64,
}

/// Finds the integer supercell closest to a cube for `cells` original cells.
///
/// The search starts from the rounded ideal matrix `a_0 M^-1` and enumerates
/// integer perturbations from -2 to +2 in every entry, matching ASE's
/// `find_optimal_cell_shape` search. It keeps the matrix with determinant
/// `cells` that minimizes ASE's length deviation,
/// `sqrt(sum((l_i / a_0 - 1)^2))`, where `a_0` is the cubic length of the
/// supercell.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for `cells == 0` or when no triple exists,
/// or a supercell error.
pub fn optimal_supercell(structure: &Structure, cells: u32) -> Result<SupercellChoice, Error> {
    if cells == 0 {
        return Err(Error::InvalidInput(
            "the target cell count must be positive".to_owned(),
        ));
    }
    let target_length = (f64::from(cells) * structure.lattice().volume()).cbrt();
    let matrix = structure.lattice().matrix();
    let inverse = structure.lattice().inverse();
    let ideal = inverse.map(|row| row.map(|value| value * target_length));
    let start = ideal.map(|row| row.map(|value| value.round_ties_even() as i32));
    let target = i64::from(cells);
    let mut best: Option<([[i32; 3]; 3], f64)> = None;
    let offsets = -2..=2;
    for a0 in offsets.clone() {
        for a1 in offsets.clone() {
            for a2 in offsets.clone() {
                for b0 in offsets.clone() {
                    for b1 in offsets.clone() {
                        for b2 in offsets.clone() {
                            for c0 in offsets.clone() {
                                for c1 in offsets.clone() {
                                    for c2 in offsets.clone() {
                                        let candidate = [
                                            [
                                                start[0][0].saturating_add(a0),
                                                start[0][1].saturating_add(a1),
                                                start[0][2].saturating_add(a2),
                                            ],
                                            [
                                                start[1][0].saturating_add(b0),
                                                start[1][1].saturating_add(b1),
                                                start[1][2].saturating_add(b2),
                                            ],
                                            [
                                                start[2][0].saturating_add(c0),
                                                start[2][1].saturating_add(c1),
                                                start[2][2].saturating_add(c2),
                                            ],
                                        ];
                                        if determinant_i32(candidate) != target {
                                            continue;
                                        }
                                        let rows = candidate.map(|row| row.map(f64::from));
                                        let transformed = multiply(rows, matrix);
                                        let lengths = transformed.map(norm);
                                        let mut score = 0.0;
                                        for length in lengths {
                                            let difference = length / target_length - 1.0;
                                            score += difference * difference;
                                        }
                                        let score = score.sqrt();
                                        let replace = match &best {
                                            Some((current, current_score)) => {
                                                if score < *current_score - 1e-12 {
                                                    true
                                                } else if (score - *current_score).abs() <= 1e-12 {
                                                    candidate < *current
                                                } else {
                                                    false
                                                }
                                            }
                                            None => true,
                                        };
                                        if replace {
                                            best = Some((candidate, score));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    let Some((matrix, score)) = best else {
        return Err(Error::InvalidInput(format!(
            "no supercell with {cells} cells was found"
        )));
    };
    let structure = structure.supercell_matrix(matrix.map(|row| row.map(f64::from)))?;
    Ok(SupercellChoice {
        matrix: matrix.map(|row| row.map(f64::from)),
        structure,
        cells,
        score,
    })
}

fn determinant_i32(matrix: [[i32; 3]; 3]) -> i64 {
    let [[a, b, c], [d, e, f], [g, h, i]] = matrix;
    i64::from(a) * (i64::from(e) * i64::from(i) - i64::from(f) * i64::from(h))
        - i64::from(b) * (i64::from(d) * i64::from(i) - i64::from(f) * i64::from(g))
        + i64::from(c) * (i64::from(d) * i64::from(h) - i64::from(e) * i64::from(g))
}

fn multiply(left: [[f64; 3]; 3], right: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut result = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            for k in 0..3 {
                result[row][column] += left[row][k] * right[k][column];
            }
        }
    }
    result
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

fn norm(vector: [f64; 3]) -> f64 {
    dot(vector, vector).sqrt()
}
