//! Lattice mappings and normalized site matching for interstitial grouping.
//!
//! Reimplements the subset of pymatgen `StructureMatcher` used by
//! `VoronoiInterstitialGenerator`: unimodular lattice mappings within the
//! default length/angle tolerances, a linear assignment minimized by the
//! Hungarian algorithm, and a normalized maximum displacement criterion.

use std::cmp::Ordering;

use xtalforge_core::Lattice;

/// Row-major 3x3 affine matrix in fractional coordinates.
pub(crate) type Matrix3 = [[f64; 3]; 3];

/// Unimodular lattice mappings with matching lengths and angles.
///
/// Returns the inverse mapping matrices so that fractional coordinates are
/// transformed with [`row_mul`], as in pymatgen `Lattice.find_all_mappings`.
pub(crate) fn lattice_mappings(lattice: &Lattice, ltol: f64, angle_tol: f64) -> Vec<Matrix3> {
    let lengths = lattice.lengths();
    let angles = lattice.angles();
    let maximum = lengths.iter().copied().fold(0.0_f64, f64::max);
    let radius = maximum * (1.0 + ltol);
    let inverse = lattice.inverse();
    let mut bounds = [0_i32; 3];
    for (column, bound) in bounds.iter_mut().enumerate() {
        let values = match column {
            0 => [inverse[0][0], inverse[1][0], inverse[2][0]],
            1 => [inverse[0][1], inverse[1][1], inverse[2][1]],
            _ => [inverse[0][2], inverse[1][2], inverse[2][2]],
        };
        let norm = (values[0] * values[0] + values[1] * values[1] + values[2] * values[2]).sqrt();
        *bound = (radius * norm).ceil() as i32 + 1;
    }
    let [b0, b1, b2] = bounds;
    let mut by_length: Vec<Vec<([i32; 3], [f64; 3])>> = vec![Vec::new(); 3];
    for i in -b0..=b0 {
        for j in -b1..=b1 {
            for k in -b2..=b2 {
                if i == 0 && j == 0 && k == 0 {
                    continue;
                }
                let cart = lattice.to_cart([f64::from(i), f64::from(j), f64::from(k)]);
                let length = (cart[0] * cart[0] + cart[1] * cart[1] + cart[2] * cart[2]).sqrt();
                for (slot, target) in by_length.iter_mut().zip(lengths) {
                    if target > 0.0
                        && length / target < 1.0 + ltol
                        && length / target > 1.0 / (1.0 + ltol)
                    {
                        slot.push(([i, j, k], cart));
                    }
                }
            }
        }
    }
    let Some(first_group) = by_length.first() else {
        return Vec::new();
    };
    let Some(second_group) = by_length.get(1) else {
        return Vec::new();
    };
    let Some(third_group) = by_length.get(2) else {
        return Vec::new();
    };
    let alpha = angles.first().copied().unwrap_or(90.0);
    let beta = angles.get(1).copied().unwrap_or(90.0);
    let gamma = angles.get(2).copied().unwrap_or(90.0);
    let mut matrices: Vec<Matrix3> = Vec::new();
    for (a_frac, a_cart) in first_group {
        for (b_frac, b_cart) in second_group {
            if !angle_close(*a_cart, *b_cart, gamma, angle_tol) {
                continue;
            }
            for (c_frac, c_cart) in third_group {
                if !angle_close(*b_cart, *c_cart, alpha, angle_tol)
                    || !angle_close(*a_cart, *c_cart, beta, angle_tol)
                {
                    continue;
                }
                let matrix_i = [*a_frac, *b_frac, *c_frac];
                let det = determinant_i32(matrix_i);
                if det.abs() != 1 {
                    continue;
                }
                let matrix = matrix_i.map(|row| row.map(f64::from));
                let Some(inverse) = inverse_3x3(matrix, f64::from(det)) else {
                    continue;
                };
                if !matrices.contains(&inverse) {
                    matrices.push(inverse);
                }
            }
        }
    }
    matrices.sort_by(compare_matrices);
    matrices
}

/// Multiplies a fractional row vector by a matrix.
pub(crate) fn row_mul(frac: [f64; 3], matrix: &Matrix3) -> [f64; 3] {
    [
        frac[0] * matrix[0][0] + frac[1] * matrix[1][0] + frac[2] * matrix[2][0],
        frac[0] * matrix[0][1] + frac[1] * matrix[1][1] + frac[2] * matrix[2][1],
        frac[0] * matrix[0][2] + frac[1] * matrix[1][2] + frac[2] * matrix[2][2],
    ]
}

/// Tests one lattice mapping with the inserted site anchored to its image.
pub(crate) fn fits_mapping(
    lattice: &Lattice,
    host_frac: &[[f64; 3]],
    groups: &[Vec<usize>],
    mapped_host: &[[f64; 3]],
    source_inserted: [f64; 3],
    target_inserted: [f64; 3],
) -> bool {
    let n_atoms = host_frac.len() + 1;
    let normalization = (n_atoms as f64 / lattice.volume()).cbrt();
    let translation = [
        source_inserted[0] - target_inserted[0],
        source_inserted[1] - target_inserted[1],
        source_inserted[2] - target_inserted[2],
    ];
    let mut vectors: Vec<[f64; 3]> = Vec::with_capacity(host_frac.len());
    for group in groups {
        let size = group.len();
        if size == 0 {
            continue;
        }
        let mut cost = vec![vec![0.0_f64; size]; size];
        let mut shortest = vec![vec![[0.0_f64; 3]; size]; size];
        for (row, &source_index) in group.iter().enumerate() {
            let Some(&source) = mapped_host.get(source_index) else {
                continue;
            };
            for (column, &target_index) in group.iter().enumerate() {
                let Some(&target) = host_frac.get(target_index) else {
                    continue;
                };
                let delta = [
                    source[0] - (target[0] + translation[0]),
                    source[1] - (target[1] + translation[1]),
                    source[2] - (target[2] + translation[2]),
                ];
                let (image, _) = lattice.minimum_image(delta);
                let cart = lattice.to_cart(image);
                let distance = cart[0] * cart[0] + cart[1] * cart[1] + cart[2] * cart[2];
                if let Some(row_cost) = cost.get_mut(row)
                    && let Some(slot) = row_cost.get_mut(column)
                {
                    *slot = distance;
                }
                if let Some(row_vectors) = shortest.get_mut(row)
                    && let Some(slot) = row_vectors.get_mut(column)
                {
                    *slot = cart;
                }
            }
        }
        let assignment = hungarian(&cost);
        for (row, &column) in assignment.iter().enumerate() {
            if let Some(vector) = shortest
                .get(row)
                .and_then(|row_vectors| row_vectors.get(column))
                .copied()
            {
                vectors.push(vector);
            }
        }
    }
    let count = (vectors.len() + 1) as f64;
    let mut mean = [0.0_f64; 3];
    for vector in &vectors {
        mean[0] += vector[0];
        mean[1] += vector[1];
        mean[2] += vector[2];
    }
    mean = [mean[0] / count, mean[1] / count, mean[2] / count];
    let mut maximum = (mean[0] * mean[0] + mean[1] * mean[1] + mean[2] * mean[2]).sqrt();
    for vector in &vectors {
        let delta = [
            vector[0] - mean[0],
            vector[1] - mean[1],
            vector[2] - mean[2],
        ];
        maximum =
            maximum.max((delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt());
    }
    maximum * normalization < 0.3
}

fn hungarian(cost: &[Vec<f64>]) -> Vec<usize> {
    let n = cost.len();
    if n == 0 {
        return Vec::new();
    }
    let mut u = vec![0.0_f64; n + 1];
    let mut v = vec![0.0_f64; n + 1];
    let mut p = vec![0_usize; n + 1];
    let mut way = vec![0_usize; n + 1];
    for row in 1..=n {
        if let Some(slot) = p.get_mut(0) {
            *slot = row;
        }
        let mut column = 0_usize;
        let mut minimum = vec![f64::INFINITY; n + 1];
        let mut used = vec![false; n + 1];
        loop {
            if let Some(slot) = used.get_mut(column) {
                *slot = true;
            }
            let current_row = p.get(column).copied().unwrap_or(0);
            let mut delta = f64::INFINITY;
            let mut next_column = 0_usize;
            for candidate in 1..=n {
                if used.get(candidate).copied().unwrap_or(false) {
                    continue;
                }
                let value = cost
                    .get(current_row.saturating_sub(1))
                    .and_then(|row| row.get(candidate.saturating_sub(1)))
                    .copied()
                    .unwrap_or(0.0)
                    - u.get(current_row).copied().unwrap_or(0.0)
                    - v.get(candidate).copied().unwrap_or(0.0);
                if let Some(slot) = minimum.get_mut(candidate) {
                    if value < *slot {
                        *slot = value;
                        if let Some(position) = way.get_mut(candidate) {
                            *position = column;
                        }
                    }
                    if *slot < delta {
                        delta = *slot;
                        next_column = candidate;
                    }
                }
            }
            for candidate in 0..=n {
                if used.get(candidate).copied().unwrap_or(false) {
                    let paired = p.get(candidate).copied().unwrap_or(0);
                    if let Some(slot) = u.get_mut(paired) {
                        *slot += delta;
                    }
                    if let Some(slot) = v.get_mut(candidate) {
                        *slot -= delta;
                    }
                } else if let Some(slot) = minimum.get_mut(candidate) {
                    *slot -= delta;
                }
            }
            column = next_column;
            if p.get(column).copied().unwrap_or(0) == 0 {
                break;
            }
        }
        while column != 0 {
            let previous = way.get(column).copied().unwrap_or(0);
            let paired = p.get(previous).copied().unwrap_or(0);
            if let Some(slot) = p.get_mut(column) {
                *slot = paired;
            }
            column = previous;
        }
    }
    let mut assignment = vec![0_usize; n];
    for column in 1..=n {
        let row = p.get(column).copied().unwrap_or(0);
        if row >= 1
            && row <= n
            && let Some(slot) = assignment.get_mut(row - 1)
        {
            *slot = column - 1;
        }
    }
    assignment
}

fn compare_matrices(first: &[[f64; 3]; 3], second: &[[f64; 3]; 3]) -> Ordering {
    for (left_row, right_row) in first.iter().zip(second) {
        for (left, right) in left_row.iter().zip(right_row) {
            let order = left.partial_cmp(right).unwrap_or(Ordering::Equal);
            if order != Ordering::Equal {
                return order;
            }
        }
    }
    Ordering::Equal
}

fn angle_close(first: [f64; 3], second: [f64; 3], target: f64, tolerance: f64) -> bool {
    let dot = first[0] * second[0] + first[1] * second[1] + first[2] * second[2];
    let first_norm = (first[0] * first[0] + first[1] * first[1] + first[2] * first[2]).sqrt();
    let second_norm =
        (second[0] * second[0] + second[1] * second[1] + second[2] * second[2]).sqrt();
    if first_norm <= 1e-12 || second_norm <= 1e-12 {
        return false;
    }
    let cosine = (dot / (first_norm * second_norm)).clamp(-1.0, 1.0);
    (cosine.acos().to_degrees() - target).abs() <= tolerance
}

fn determinant_i32(matrix: [[i32; 3]; 3]) -> i32 {
    let [[a, b, c], [d, e, f], [g, h, i]] = matrix;
    a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g)
}

fn inverse_3x3(matrix: Matrix3, det: f64) -> Option<Matrix3> {
    if det.abs() < 1e-12 {
        return None;
    }
    let [[a, b, c], [d, e, f], [g, h, i]] = matrix;
    Some([
        [
            (e * i - f * h) / det,
            (c * h - b * i) / det,
            (b * f - c * e) / det,
        ],
        [
            (f * g - d * i) / det,
            (a * i - c * g) / det,
            (c * d - a * f) / det,
        ],
        [
            (d * h - e * g) / det,
            (b * g - a * h) / det,
            (a * e - b * d) / det,
        ],
    ])
}
