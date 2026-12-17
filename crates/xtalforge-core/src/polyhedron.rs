#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed-size numeric kernels

//! Convex polyhedra as intersections of half-spaces (Task 9.3.1, 9.4.3).
//!
//! The periodic Voronoi cell and the Wulff construction are both the bounded
//! intersection of a set of half-spaces `n . x <= d`. This module builds that
//! polyhedron by clipping a large cube face by face, and reports its volume,
//! area, centroid and per-face geometry. The algorithm is exact for convex
//! input and deterministic: clipping order is the plane order.

use std::f64::consts::PI;

use serde::{Deserialize, Serialize};

use crate::Error;
use crate::polyhedron_helpers::{
    add, cap_face, cross, dot, norm, normalize, push_vertex, subtract,
};

/// One half-space `normal . x <= offset`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HalfSpace {
    /// Outward normal, not necessarily normalized.
    pub normal: [f64; 3],
    /// Plane offset along the normal.
    pub offset: f64,
}

impl HalfSpace {
    /// Creates a half-space.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidInput`] for a non-finite or zero normal and a
    /// non-finite offset.
    pub fn new(normal: [f64; 3], offset: f64) -> Result<Self, Error> {
        if !normal.iter().all(|value| value.is_finite()) {
            return Err(Error::InvalidInput(
                "half-space normal must be finite".to_owned(),
            ));
        }
        let norm = (normal[0] * normal[0] + normal[1] * normal[1] + normal[2] * normal[2]).sqrt();
        if norm < 1e-12 {
            return Err(Error::InvalidInput(
                "half-space normal must not be zero".to_owned(),
            ));
        }
        if !offset.is_finite() {
            return Err(Error::InvalidInput(
                "half-space offset must be finite".to_owned(),
            ));
        }
        Ok(Self {
            normal: [normal[0] / norm, normal[1] / norm, normal[2] / norm],
            offset: offset / norm,
        })
    }

    /// Signed distance of a point from the boundary, positive inside.
    #[must_use]
    pub fn signed_distance(&self, point: [f64; 3]) -> f64 {
        self.offset - dot(self.normal, point)
    }
}

/// A convex polyhedron with ordered faces.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Polyhedron {
    /// Vertex coordinates.
    pub vertices: Vec<[f64; 3]>,
    /// Faces as ordered vertex indices with an outward orientation.
    pub faces: Vec<Vec<usize>>,
}

impl Polyhedron {
    /// Intersects the half-spaces, starting from a box large enough to contain
    /// every finite intersection.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidInput`] for an empty plane list or a
    /// degenerate intersection.
    pub fn from_half_spaces(planes: &[HalfSpace]) -> Result<Self, Error> {
        match Self::from_half_spaces_optional(planes)? {
            Some(polyhedron) => Ok(polyhedron),
            None => Err(Error::InvalidInput(
                "the half-spaces have an empty intersection".to_owned(),
            )),
        }
    }

    /// Like [`Polyhedron::from_half_spaces`], but returns `None` for an empty
    /// intersection so weighted Voronoi sites with no power cell can be kept.
    pub(crate) fn from_half_spaces_optional(planes: &[HalfSpace]) -> Result<Option<Self>, Error> {
        if planes.is_empty() {
            return Err(Error::InvalidInput(
                "a polyhedron needs at least one half-space".to_owned(),
            ));
        }
        let extent = planes
            .iter()
            .map(|plane| plane.offset.abs())
            .fold(1.0_f64, f64::max)
            * 4.0
            + 10.0;
        let mut polyhedron = Self::cube(extent);
        for plane in planes {
            polyhedron = polyhedron.clip(plane, 1e-10 * extent);
            if polyhedron.faces.is_empty() {
                return Ok(None);
            }
        }
        Ok(Some(polyhedron))
    }

    /// Axis-aligned cube centred at the origin.
    #[must_use]
    pub fn cube(extent: f64) -> Self {
        let e = extent.abs().max(1e-3);
        let vertices = vec![
            [-e, -e, -e],
            [e, -e, -e],
            [e, e, -e],
            [-e, e, -e],
            [-e, -e, e],
            [e, -e, e],
            [e, e, e],
            [-e, e, e],
        ];
        let faces = vec![
            vec![0, 3, 2, 1],
            vec![4, 5, 6, 7],
            vec![0, 1, 5, 4],
            vec![1, 2, 6, 5],
            vec![2, 3, 7, 6],
            vec![3, 0, 4, 7],
        ];
        Self { vertices, faces }
    }

    /// Clips the polyhedron by one half-space.
    #[must_use]
    pub fn clip(&self, plane: &HalfSpace, epsilon: f64) -> Self {
        let distances: Vec<f64> = self
            .vertices
            .iter()
            .map(|vertex| plane.signed_distance(*vertex))
            .collect();
        let mut vertices = Vec::new();
        let mut faces = Vec::new();
        let mut cap_points: Vec<[f64; 3]> = Vec::new();
        for face in &self.faces {
            let mut polygon: Vec<usize> = Vec::new();
            for (position, &current) in face.iter().enumerate() {
                let Some(&next) = face.get((position + 1) % face.len()) else {
                    continue;
                };
                let (Some(&d_current), Some(&d_next)) =
                    (distances.get(current), distances.get(next))
                else {
                    continue;
                };
                let inside_current = d_current >= -epsilon;
                let inside_next = d_next >= -epsilon;
                if inside_current {
                    push_vertex(&mut vertices, &mut polygon, self.vertices[current]);
                }
                if inside_current != inside_next {
                    let denominator = d_current - d_next;
                    if denominator.abs() > 1e-30 {
                        let t = (d_current / denominator).clamp(0.0, 1.0);
                        let Some(&a) = self.vertices.get(current) else {
                            continue;
                        };
                        let Some(&b) = self.vertices.get(next) else {
                            continue;
                        };
                        let point = [
                            a[0] + (b[0] - a[0]) * t,
                            a[1] + (b[1] - a[1]) * t,
                            a[2] + (b[2] - a[2]) * t,
                        ];
                        push_vertex(&mut vertices, &mut polygon, point);
                        cap_points.push(point);
                    }
                }
            }
            if polygon.len() >= 3 {
                faces.push(polygon);
            }
        }
        if let Some(cap) = cap_face(vertices.as_slice(), &cap_points, plane.normal) {
            faces.push(cap);
        }
        Self { vertices, faces }
    }

    /// Unit outward normal of a face, from its vertex order.
    #[must_use]
    pub fn face_normal(&self, face: usize) -> Option<[f64; 3]> {
        let indices = self.faces.get(face)?;
        let first = *self.vertices.get(*indices.first()?)?;
        let mut normal = [0.0; 3];
        for (position, &index) in indices.iter().enumerate() {
            let next = *indices.get((position + 1) % indices.len())?;
            let a = self.vertices.get(index)?;
            let b = self.vertices.get(next)?;
            normal[0] += (a[1] - b[1]) * (a[2] + b[2]);
            normal[1] += (a[2] - b[2]) * (a[0] + b[0]);
            normal[2] += (a[0] - b[0]) * (a[1] + b[1]);
        }
        let norm = norm(normal);
        if norm < 1e-12 {
            return None;
        }
        let outward = dot(normal, subtract(first, self.centroid())) > 0.0;
        let sign = if outward { 1.0 } else { -1.0 };
        Some([
            normal[0] * sign / norm,
            normal[1] * sign / norm,
            normal[2] * sign / norm,
        ])
    }

    /// Area of one face.
    #[must_use]
    pub fn face_area(&self, face: usize) -> f64 {
        let Some(indices) = self.faces.get(face) else {
            return 0.0;
        };
        let Some(&first) = indices.first() else {
            return 0.0;
        };
        let Some(&origin) = self.vertices.get(first) else {
            return 0.0;
        };
        let mut area = 0.0;
        for position in 1..indices.len().saturating_sub(1) {
            let (Some(&i), Some(&j)) = (indices.get(position), indices.get(position + 1)) else {
                continue;
            };
            let (Some(&a), Some(&b)) = (self.vertices.get(i), self.vertices.get(j)) else {
                continue;
            };
            area += 0.5 * norm(cross(subtract(a, origin), subtract(b, origin)));
        }
        area
    }

    /// Total surface area.
    #[must_use]
    pub fn surface_area(&self) -> f64 {
        (0..self.faces.len()).map(|face| self.face_area(face)).sum()
    }

    /// Volume by the signed tetrahedra of each face around the origin.
    #[must_use]
    pub fn volume(&self) -> f64 {
        let mut volume = 0.0;
        for indices in &self.faces {
            let Some(&first) = indices.first() else {
                continue;
            };
            let Some(&origin) = self.vertices.get(first) else {
                continue;
            };
            for position in 1..indices.len().saturating_sub(1) {
                let (Some(&i), Some(&j)) = (indices.get(position), indices.get(position + 1))
                else {
                    continue;
                };
                let (Some(&a), Some(&b)) = (self.vertices.get(i), self.vertices.get(j)) else {
                    continue;
                };
                volume += dot(origin, cross(a, b)) / 6.0;
            }
        }
        volume.abs()
    }

    /// Centroid of the vertices; equal to the volume centroid for a simplex,
    /// and a stable centre for clipping.
    #[must_use]
    pub fn centroid(&self) -> [f64; 3] {
        let mut total = [0.0; 3];
        for vertex in &self.vertices {
            total = add(total, *vertex);
        }
        let count = self.vertices.len().max(1) as f64;
        [total[0] / count, total[1] / count, total[2] / count]
    }

    /// Face centroid.
    #[must_use]
    pub fn face_centroid(&self, face: usize) -> [f64; 3] {
        let Some(indices) = self.faces.get(face) else {
            return [0.0; 3];
        };
        let mut total = [0.0; 3];
        let mut count = 0.0;
        for &index in indices {
            if let Some(&vertex) = self.vertices.get(index) {
                total = add(total, vertex);
                count += 1.0;
            }
        }
        if count == 0.0 {
            return [0.0; 3];
        }
        [total[0] / count, total[1] / count, total[2] / count]
    }

    /// Solid angle of one face as seen from `origin`, in steradians.
    #[must_use]
    pub fn face_solid_angle(&self, face: usize, origin: [f64; 3]) -> f64 {
        let area = self.face_area(face);
        if area <= 0.0 {
            return 0.0;
        }
        let centre = subtract(self.face_centroid(face), origin);
        let distance = norm(centre);
        if distance < 1e-12 {
            return 0.0;
        }
        let Some(normal) = self.face_normal(face) else {
            return 0.0;
        };
        let cosine = dot(normal, centre) / distance;
        if cosine <= 0.0 {
            0.0
        } else {
            area * cosine / (distance * distance)
        }
    }

    /// Exact solid angle of a planar face as seen from `origin`.
    ///
    /// Orders the face vertices around a Newell normal and sums the
    /// van Oosterom--Strackee triangle solid angles, so the result does not
    /// depend on the stored vertex order or a possibly collinear first edge.
    #[must_use]
    pub fn face_solid_angle_exact(&self, face: usize, origin: [f64; 3]) -> f64 {
        let Some(indices) = self.faces.get(face) else {
            return 0.0;
        };
        if indices.len() < 3 {
            return 0.0;
        }
        let mut points: Vec<[f64; 3]> = indices
            .iter()
            .filter_map(|index| self.vertices.get(*index).copied())
            .collect();
        if points.len() < 3 {
            return 0.0;
        }
        let count = points.len() as f64;
        let centroid = points.iter().fold([0.0; 3], |sum, point| add(sum, *point));
        let centroid = [
            centroid[0] / count,
            centroid[1] / count,
            centroid[2] / count,
        ];
        let mut normal = [0.0; 3];
        for position in 0..points.len() {
            let first = subtract(points[position], centroid);
            let second = subtract(points[(position + 1) % points.len()], centroid);
            normal = add(normal, cross(first, second));
        }
        if norm(normal) < 1e-12 {
            return 0.0;
        }
        let normal = normalize(normal);
        let u = normalize(subtract(points[0], centroid));
        let v = cross(normal, u);
        points.sort_by(|left, right| {
            let angle = |point: &[f64; 3]| {
                let delta = subtract(*point, centroid);
                dot(delta, v).atan2(dot(delta, u))
            };
            angle(left).total_cmp(&angle(right))
        });
        let mut total = 0.0;
        for position in 1..points.len() - 1 {
            let a = normalize(subtract(points[0], origin));
            let b = normalize(subtract(points[position], origin));
            let c = normalize(subtract(points[position + 1], origin));
            let numerator = dot(a, cross(b, c)).abs();
            let denominator = 1.0 + dot(a, b) + dot(b, c) + dot(c, a);
            total += 2.0 * numerator.atan2(denominator);
        }
        total.abs()
    }

    /// Triangles of the surface with outward normals.
    #[must_use]
    pub fn triangles(&self) -> Vec<([f64; 3], [[f64; 3]; 3])> {
        let mut triangles = Vec::new();
        for (face, indices) in self.faces.iter().enumerate() {
            let Some(normal) = self.face_normal(face) else {
                continue;
            };
            let Some(&first) = indices.first() else {
                continue;
            };
            let Some(&origin) = self.vertices.get(first) else {
                continue;
            };
            for position in 1..indices.len().saturating_sub(1) {
                let (Some(&i), Some(&j)) = (indices.get(position), indices.get(position + 1))
                else {
                    continue;
                };
                let (Some(&a), Some(&b)) = (self.vertices.get(i), self.vertices.get(j)) else {
                    continue;
                };
                triangles.push((normal, [origin, a, b]));
            }
        }
        triangles
    }
}

/// Spherical area of a full sphere in steradians.
pub const FULL_SPHERE: f64 = 4.0 * PI;
