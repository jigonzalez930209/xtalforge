//! Linear-molecule point groups for [`crate::molecular`] (Task 24.1.4).
//!
//! A linear molecule belongs to one of two infinite groups: `C*v` when it has
//! no inversion centre and `D*h` when it does. The summary keeps the same
//! shape as the finite groups and reports zero operation counts because the
//! group is infinite; the finite operation-list APIs reject linear molecules.

use nalgebra::Vector3;

use crate::molecular::MolecularPointGroup;

/// Returns the infinite linear point group when every atom is collinear.
pub(crate) fn linear_point_group(
    points: &[(String, [f64; 3])],
    tolerance: f64,
) -> Option<MolecularPointGroup> {
    let count = points.len() as f64;
    let mut center = Vector3::zeros();
    for (_, point) in points {
        center += Vector3::new(point[0], point[1], point[2]);
    }
    center /= count;
    let vectors: Vec<Vector3<f64>> = points
        .iter()
        .map(|(_, point)| Vector3::new(point[0], point[1], point[2]) - center)
        .collect();
    let axis = vectors
        .iter()
        .copied()
        .max_by(|first, second| first.norm_squared().total_cmp(&second.norm_squared()))?;
    let length_squared = axis.norm_squared();
    if length_squared <= tolerance * tolerance {
        return None;
    }
    for vector in &vectors {
        let projected = axis * (vector.dot(&axis) / length_squared);
        if (vector - projected).norm() > tolerance {
            return None;
        }
    }
    let has_inversion = points.iter().enumerate().all(|(index, (element, _))| {
        let Some(vector) = vectors.get(index) else {
            return false;
        };
        let opposite = -vector;
        points
            .iter()
            .enumerate()
            .any(|(other, (other_element, _))| {
                other_element == element
                    && vectors
                        .get(other)
                        .is_some_and(|candidate| (candidate - opposite).norm() <= tolerance)
            })
    });
    let schoenflies = if has_inversion { "D*h" } else { "C*v" };
    Some(MolecularPointGroup {
        schoenflies: schoenflies.to_owned(),
        order: 0,
        proper_rotations: 0,
        improper_operations: 0,
        has_inversion,
        mirrors: 0,
    })
}
