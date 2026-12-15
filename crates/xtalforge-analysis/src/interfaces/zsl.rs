//! Zur and McGill lattice matching, matching pymatgen's `ZSLGenerator`.

use std::collections::BTreeSet;

use xtalforge_core::Error;

use super::{InterfaceMatch, InterfaceOptions};

const EPSILON: f64 = 1e-12;

type Vector = [f64; 2];
type Matrix = [[i32; 2]; 2];

pub(crate) fn matches(
    film_vectors: [[f64; 3]; 2],
    substrate_vectors: [[f64; 3]; 2],
    options: &InterfaceOptions,
) -> Result<Vec<InterfaceMatch>, Error> {
    validate(options)?;
    let film = canonical_plane(film_vectors)?;
    let substrate = canonical_plane(substrate_vectors)?;
    let film_area = vec_area(film[0], film[1]);
    let substrate_area = vec_area(substrate[0], substrate[1]);
    if film_area <= EPSILON || substrate_area <= EPSILON {
        return Err(Error::InvalidInput(
            "the in-plane cell has zero area".to_owned(),
        ));
    }
    let film_limit = (options.max_area / film_area).ceil() as usize;
    let substrate_limit = (options.max_area / substrate_area).ceil() as usize;
    let mut area_pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    let film_ratio = film_area / substrate_area;
    let substrate_ratio = substrate_area / film_area;
    for film_multiple in 1..film_limit {
        for substrate_multiple in 1..substrate_limit {
            let ratio = substrate_multiple as f64 / film_multiple as f64;
            if (film_ratio - ratio).abs() < options.area_ratio_tolerance {
                area_pairs.insert((film_multiple, substrate_multiple));
            }
            let reverse = film_multiple as f64 / substrate_multiple as f64;
            if (substrate_ratio - reverse).abs() < options.area_ratio_tolerance {
                area_pairs.insert((film_multiple, substrate_multiple));
            }
        }
    }
    let mut matches = Vec::new();
    for (film_multiple, substrate_multiple) in area_pairs {
        let film_transformations: Vec<Matrix> = transformation_matrices(film_multiple)
            .into_iter()
            .filter(|matrix| within_index_bound(*matrix, options.max_index))
            .collect();
        let substrate_transformations: Vec<Matrix> = transformation_matrices(substrate_multiple)
            .into_iter()
            .filter(|matrix| within_index_bound(*matrix, options.max_index))
            .collect();
        let film_reduced: Vec<[[f64; 2]; 2]> = film_transformations
            .iter()
            .map(|matrix| transform_and_reduce(*matrix, film))
            .collect();
        let substrate_reduced: Vec<[[f64; 2]; 2]> = substrate_transformations
            .iter()
            .map(|matrix| transform_and_reduce(*matrix, substrate))
            .collect();
        for (film_index, film_transformation) in film_transformations.iter().enumerate() {
            let Some(reduced_film) = film_reduced.get(film_index).copied() else {
                continue;
            };
            for (substrate_index, substrate_transformation) in
                substrate_transformations.iter().enumerate()
            {
                let Some(reduced_substrate) = substrate_reduced.get(substrate_index).copied()
                else {
                    continue;
                };
                if !same_vectors(reduced_film, reduced_substrate, options) {
                    continue;
                }
                let strain = [
                    relative_strain(reduced_film[0], reduced_substrate[0]).abs(),
                    relative_strain(reduced_film[1], reduced_substrate[1]).abs(),
                ]
                .into_iter()
                .fold(0.0_f64, f64::max);
                let angle_film = vec_angle(reduced_film[0], reduced_film[1]);
                let angle_substrate = vec_angle(reduced_substrate[0], reduced_substrate[1]);
                matches.push(InterfaceMatch {
                    film_matrix: *film_transformation,
                    substrate_matrix: *substrate_transformation,
                    film_vectors: reduced_film,
                    substrate_vectors: reduced_substrate,
                    strain,
                    angle_mismatch: (angle_film - angle_substrate).abs().to_degrees(),
                    area: vec_area(reduced_film[0], reduced_film[1]),
                });
            }
        }
    }
    matches.sort_by(|first, second| {
        first
            .area
            .partial_cmp(&second.area)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| {
                first
                    .strain
                    .partial_cmp(&second.strain)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| {
                (first.film_matrix, first.substrate_matrix)
                    .cmp(&(second.film_matrix, second.substrate_matrix))
            })
    });
    Ok(matches)
}

fn validate(options: &InterfaceOptions) -> Result<(), Error> {
    if options.max_index < 0 {
        return Err(Error::InvalidInput(
            "the interface matrix bound cannot be negative".to_owned(),
        ));
    }
    if !options.max_area.is_finite() || options.max_area <= 0.0 {
        return Err(Error::InvalidInput(
            "the interface area bound must be positive and finite".to_owned(),
        ));
    }
    for (name, value) in [
        ("area ratio tolerance", options.area_ratio_tolerance),
        ("length tolerance", options.length_tolerance),
        ("angle tolerance", options.angle_tolerance),
        ("angle ratio tolerance", options.angle_ratio_tolerance),
    ] {
        if !value.is_finite() || value < 0.0 {
            return Err(Error::InvalidInput(format!(
                "the interface {name} must be non-negative and finite"
            )));
        }
    }
    Ok(())
}

fn canonical_plane(vectors: [[f64; 3]; 2]) -> Result<[[f64; 2]; 2], Error> {
    let a = vectors[0];
    let b = vectors[1];
    let cross = cross3(a, b);
    let area = norm3(cross);
    let a_length = norm3(a);
    if area <= EPSILON || a_length <= EPSILON {
        return Err(Error::InvalidInput(
            "the in-plane cell is degenerate".to_owned(),
        ));
    }
    let normal = [cross[0] / area, cross[1] / area, cross[2] / area];
    let u = [a[0] / a_length, a[1] / a_length, a[2] / a_length];
    let v = cross3(normal, u);
    Ok([[a_length, 0.0], [dot3(b, u), dot3(b, v)]])
}

fn within_index_bound(matrix: Matrix, max_index: i32) -> bool {
    max_index == 0
        || matrix
            .iter()
            .flatten()
            .all(|value| value.abs() <= max_index)
}

fn transformation_matrices(area_multiple: usize) -> Vec<Matrix> {
    let mut matrices = Vec::new();
    for divisor in 1..=area_multiple {
        if !area_multiple.is_multiple_of(divisor) {
            continue;
        }
        let second = area_multiple / divisor;
        for shear in 0..second {
            matrices.push([[divisor as i32, shear as i32], [0, second as i32]]);
        }
    }
    matrices
}

fn transform_and_reduce(matrix: Matrix, basis: [[f64; 2]; 2]) -> [[f64; 2]; 2] {
    let first = add(
        scale(basis[0], f64::from(matrix[0][0])),
        scale(basis[1], f64::from(matrix[0][1])),
    );
    let second = add(
        scale(basis[0], f64::from(matrix[1][0])),
        scale(basis[1], f64::from(matrix[1][1])),
    );
    reduce_vectors(first, second)
}

fn reduce_vectors(a: Vector, b: Vector) -> [Vector; 2] {
    if dot(a, b) < 0.0 {
        return reduce_vectors(a, [-b[0], -b[1]]);
    }
    let norm_b = norm(b);
    if norm(a) > norm_b {
        return reduce_vectors(b, a);
    }
    let sum = add(b, a);
    if norm_b > norm(sum) {
        return reduce_vectors(a, sum);
    }
    let difference = subtract(b, a);
    if norm_b > norm(difference) {
        return reduce_vectors(a, difference);
    }
    [a, b]
}

fn same_vectors(film: [[f64; 2]; 2], substrate: [[f64; 2]; 2], options: &InterfaceOptions) -> bool {
    if relative_strain(film[0], substrate[0]).abs() > options.length_tolerance {
        return false;
    }
    if relative_strain(film[1], substrate[1]).abs() > options.length_tolerance {
        return false;
    }
    if relative_angle(film, substrate).abs() > options.angle_ratio_tolerance {
        return false;
    }
    let film_angle = vec_angle(film[0], film[1]);
    let substrate_angle = vec_angle(substrate[0], substrate[1]);
    (film_angle - substrate_angle).abs().to_degrees() <= options.angle_tolerance
}

fn relative_strain(film: Vector, substrate: Vector) -> f64 {
    norm(substrate) / norm(film) - 1.0
}

fn relative_angle(film: [[f64; 2]; 2], substrate: [[f64; 2]; 2]) -> f64 {
    vec_angle(substrate[0], substrate[1]) / vec_angle(film[0], film[1]) - 1.0
}

fn vec_angle(first: Vector, second: Vector) -> f64 {
    (first[0] * second[1] - first[1] * second[0])
        .abs()
        .atan2(dot(first, second))
}

fn vec_area(first: Vector, second: Vector) -> f64 {
    (first[0] * second[1] - first[1] * second[0]).abs()
}

fn add(first: Vector, second: Vector) -> Vector {
    [first[0] + second[0], first[1] + second[1]]
}

fn subtract(first: Vector, second: Vector) -> Vector {
    [first[0] - second[0], first[1] - second[1]]
}

fn scale(vector: Vector, factor: f64) -> Vector {
    [vector[0] * factor, vector[1] * factor]
}

fn dot(first: Vector, second: Vector) -> f64 {
    first[0] * second[0] + first[1] * second[1]
}

fn norm(vector: Vector) -> f64 {
    dot(vector, vector).sqrt()
}

fn cross3(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
}

fn dot3(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

fn norm3(vector: [f64; 3]) -> f64 {
    dot3(vector, vector).sqrt()
}
