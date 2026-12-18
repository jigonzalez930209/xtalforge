#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed-size numeric kernels

//! Periodic Voronoi tessellation (Task 9.3.1).
//!
//! Every Voronoi cell is the intersection of the bisector half-spaces of the
//! atoms within a cutoff. The cell is clipped exactly with
//! [`crate::polyhedron`], and each face is assigned to the neighbor that
//! created it, which yields solid-angle weights for coordination analysis.

use std::collections::BTreeSet;

use serde::{Deserialize, Serialize};

use crate::polyhedron::{HalfSpace, Polyhedron};
use crate::polyhedron_helpers::norm;
use crate::{Error, Structure, neighbors};

/// Largest cutoff used when growing an open exact Voronoi cell.
const MAX_EXACT_CUTOFF: f64 = 64.0;

/// One face of a Voronoi cell and the neighbor it belongs to.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct VoronoiNeighbor {
    /// P1 index of the neighboring atom.
    pub index: usize,
    /// Lattice image of the neighbor relative to the central atom.
    pub image: [i32; 3],
    /// Distance in Angstrom.
    pub distance: f64,
    /// Face area in square Angstrom.
    pub area: f64,
    /// Solid angle of the face in steradians.
    pub solid_angle: f64,
}

/// The Voronoi cell of one atom.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VoronoiCell {
    /// P1 index of the central atom.
    pub index: usize,
    /// Cell volume in cubic Angstrom.
    pub volume: f64,
    /// Faces ordered by decreasing solid angle.
    pub neighbors: Vec<VoronoiNeighbor>,
    /// Voronoi vertices relative to the central atom, in Cartesian
    /// coordinates.
    pub vertices: Vec<[f64; 3]>,
    /// Undirected polyhedron edges as sorted vertex-index pairs.
    #[serde(default)]
    pub edges: Vec<[usize; 2]>,
}

/// All Voronoi cells of a structure.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VoronoiReport {
    /// One cell per P1 atom, in atom order.
    pub cells: Vec<VoronoiCell>,
    /// Sum of the cell volumes, which equals the cell volume when the cutoff
    /// captured every relevant face.
    pub total_volume: f64,
}

/// Computes the periodic Voronoi cell of every atom within `cutoff` Angstrom.
///
/// The cutoff must include the faces of the cell. A value of at least twice
/// the longest nearest-neighbor distance is safe and is documented on the
/// algorithm page.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a non-positive cutoff, a structure with
/// fewer than two atoms, or a neighbor whose Voronoi cell is empty.
pub fn voronoi(structure: &Structure, cutoff: f64) -> Result<VoronoiReport, Error> {
    tessellate(structure, cutoff, None, false)
}

/// Computes the Voronoi cell with exact spherical-polygon solid angles.
///
/// The tessellation is identical to [`voronoi`]; only the face solid angles
/// use the pymatgen-compatible exact formula instead of the planar estimate.
/// pymatgen grows the search cutoff when the tessellation leaves an open
/// cell, so each open cell doubles its cutoff and retries until every face is
/// bounded by a neighbor plane (at most four doublings, capped at 64 A).
///
/// # Errors
///
/// Returns the errors of [`voronoi`], and [`Error::InvalidInput`] when a cell
/// is still open after four doublings of the cutoff.
pub fn voronoi_exact(structure: &Structure, cutoff: f64) -> Result<VoronoiReport, Error> {
    tessellate(structure, cutoff, None, true)
}

/// Computes the periodic radical (power) Voronoi cell of every atom.
///
/// `radii[i]` is the sphere radius of P1 atom `i`; the bisector between two
/// atoms is the radical plane, where the power distances
/// `|x - centre|^2 - radius^2` are equal. Radii in the input order of the
/// expanded P1 cell are accepted, so the caller must pass one non-negative
/// finite value per P1 atom. A weighted site whose power cell is empty keeps
/// its position in the report as a zero-volume cell with no faces or vertices.
///
/// # Errors
///
/// Returns the errors of [`voronoi`] and [`Error::InvalidInput`] when the
/// radius list length differs from the P1 atom count or a radius is negative
/// or non-finite.
pub fn radical_voronoi(
    structure: &Structure,
    cutoff: f64,
    radii: &[f64],
) -> Result<VoronoiReport, Error> {
    if radii
        .iter()
        .any(|radius| !radius.is_finite() || *radius < 0.0)
    {
        return Err(Error::InvalidInput(
            "Voronoi radii must be finite and non-negative".to_owned(),
        ));
    }
    tessellate(structure, cutoff, Some(radii), false)
}

fn tessellate(
    structure: &Structure,
    cutoff: f64,
    radii: Option<&[f64]>,
    exact: bool,
) -> Result<VoronoiReport, Error> {
    if !cutoff.is_finite() || cutoff <= 0.0 {
        return Err(Error::InvalidInput(format!(
            "Voronoi cutoff must be positive and finite, got {cutoff}"
        )));
    }
    let p1 = structure.p1()?;
    if p1.atoms.len() < 2 {
        return Err(Error::InvalidInput(
            "Voronoi tessellation needs at least two atoms".to_owned(),
        ));
    }
    if let Some(radii) = radii
        && radii.len() != p1.atoms.len()
    {
        return Err(Error::InvalidInput(format!(
            "Voronoi needs one radius per P1 atom, got {} for {} atoms",
            radii.len(),
            p1.atoms.len()
        )));
    }
    let matrix = p1.lattice.matrix();
    let cart: Vec<[f64; 3]> = p1
        .atoms
        .iter()
        .map(|atom| p1.lattice.to_cart(atom.frac))
        .collect();
    let p1_structure = p1_to_structure(&p1)?;
    let pairs = neighbors(&p1_structure, cutoff)?;
    let mut adjacency: Vec<Vec<(usize, [i32; 3], f64)>> = vec![Vec::new(); p1.atoms.len()];
    for pair in pairs {
        let Some(first) = adjacency.get_mut(pair.i) else {
            continue;
        };
        first.push((pair.j, pair.image, pair.distance));
        let Some(second) = adjacency.get_mut(pair.j) else {
            continue;
        };
        second.push((
            pair.i,
            [-pair.image[0], -pair.image[1], -pair.image[2]],
            pair.distance,
        ));
    }
    let mut cells = Vec::with_capacity(p1.atoms.len());
    let mut total_volume = 0.0;
    for index in 0..p1.atoms.len() {
        let Some(entries) = adjacency.get(index) else {
            continue;
        };
        if entries.is_empty() {
            return Err(Error::InvalidInput(format!(
                "atom {index} has no neighbor within {cutoff} Angstrom"
            )));
        }
        let built = build_cell(&matrix, &cart, index, entries, radii, exact)?;
        let (mut cell, mut cell_closed) = match built {
            Some(cell) => cell,
            None if radii.is_some() => {
                cells.push(VoronoiCell {
                    index,
                    volume: 0.0,
                    neighbors: Vec::new(),
                    vertices: Vec::new(),
                    edges: Vec::new(),
                });
                continue;
            }
            None => {
                return Err(Error::InvalidInput(
                    "the half-spaces have an empty intersection".to_owned(),
                ));
            }
        };
        if exact && !cell_closed {
            let mut current = cutoff;
            for _ in 0..4 {
                if current >= MAX_EXACT_CUTOFF {
                    break;
                }
                current = (current * 2.0).min(MAX_EXACT_CUTOFF);
                let grown_entries = atom_entries(&p1_structure, index, current)?;
                if grown_entries.is_empty() {
                    return Err(Error::InvalidInput(format!(
                        "atom {index} has no neighbor within {current} Angstrom"
                    )));
                }
                let built = build_cell(&matrix, &cart, index, &grown_entries, radii, exact)?;
                let Some((grown, grown_closed)) = built else {
                    return Err(Error::InvalidInput(
                        "the half-spaces have an empty intersection".to_owned(),
                    ));
                };
                cell = grown;
                cell_closed = grown_closed;
                if cell_closed {
                    break;
                }
            }
            if !cell_closed {
                return Err(Error::InvalidInput(format!(
                    "the Voronoi cell of atom {index} is still open with a cutoff of {current} Angstrom"
                )));
            }
        }
        total_volume += cell.volume;
        cells.push(cell);
    }
    Ok(VoronoiReport {
        cells,
        total_volume,
    })
}

fn atom_entries(
    structure: &Structure,
    index: usize,
    cutoff: f64,
) -> Result<Vec<(usize, [i32; 3], f64)>, Error> {
    let mut entries = Vec::new();
    for pair in neighbors(structure, cutoff)? {
        if pair.i == index {
            entries.push((pair.j, pair.image, pair.distance));
        } else if pair.j == index {
            entries.push((
                pair.i,
                [-pair.image[0], -pair.image[1], -pair.image[2]],
                pair.distance,
            ));
        }
    }
    Ok(entries)
}

fn build_cell(
    matrix: &[[f64; 3]; 3],
    cart: &[[f64; 3]],
    index: usize,
    entries: &[(usize, [i32; 3], f64)],
    radii: Option<&[f64]>,
    exact: bool,
) -> Result<Option<(VoronoiCell, bool)>, Error> {
    let Some(&centre) = cart.get(index) else {
        return Err(Error::InvalidInput(format!("no atom {index}")));
    };
    let equal_radii = match radii {
        None => true,
        Some(values) => values.iter().all(|value| Some(value) == values.first()),
    };
    let mut ordered: Vec<(usize, [i32; 3], f64)> = entries.to_vec();
    ordered.sort_by(|first, second| {
        first
            .2
            .total_cmp(&second.2)
            .then_with(|| (first.0, first.1).cmp(&(second.0, second.1)))
    });
    let mut candidates = Vec::with_capacity(ordered.len());
    for (other, image, distance) in ordered {
        let Some(&target) = cart.get(other) else {
            continue;
        };
        let shifted = [
            target[0]
                + f64::from(image[0]) * matrix[0][0]
                + f64::from(image[1]) * matrix[1][0]
                + f64::from(image[2]) * matrix[2][0],
            target[1]
                + f64::from(image[0]) * matrix[0][1]
                + f64::from(image[1]) * matrix[1][1]
                + f64::from(image[2]) * matrix[2][1],
            target[2]
                + f64::from(image[0]) * matrix[0][2]
                + f64::from(image[1]) * matrix[1][2]
                + f64::from(image[2]) * matrix[2][2],
        ];
        let normal = [
            shifted[0] - centre[0],
            shifted[1] - centre[1],
            shifted[2] - centre[2],
        ];
        let offset = 0.5 * distance * distance
            + radii.map_or(0.0, |values| {
                0.5 * (values[index] * values[index] - values[other] * values[other])
            });
        let plane = HalfSpace::new(normal, offset)?;
        candidates.push((
            plane,
            (
                [
                    normal[0] / distance,
                    normal[1] / distance,
                    normal[2] / distance,
                ],
                offset / distance,
                other,
                image,
                distance,
            ),
        ));
    }
    let extent = candidates
        .iter()
        .map(|(plane, _)| plane.offset.abs())
        .fold(1.0_f64, f64::max)
        * 4.0
        + 10.0;
    let epsilon = 1e-10 * extent;
    let mut polyhedron = Polyhedron::cube(extent);
    let mut max_norm = 3.0_f64.sqrt() * extent.abs().max(1e-3);
    let mut vectors = Vec::new();
    for (plane, vector) in &candidates {
        if equal_radii && plane.offset > max_norm {
            break;
        }
        let cuts = polyhedron
            .vertices
            .iter()
            .any(|vertex| plane.signed_distance(*vertex) < -epsilon);
        if !cuts {
            continue;
        }
        polyhedron = polyhedron.clip(plane, epsilon);
        if polyhedron.faces.is_empty() {
            return Ok(None);
        }
        max_norm = polyhedron
            .vertices
            .iter()
            .map(|vertex| norm(*vertex))
            .fold(0.0_f64, f64::max);
        vectors.push(*vector);
    }
    if polyhedron.faces.is_empty() {
        return Ok(None);
    }
    let mut faces = Vec::new();
    for (face, _) in polyhedron.faces.iter().enumerate() {
        let Some(normal) = polyhedron.face_normal(face) else {
            continue;
        };
        let Some(&first) = polyhedron
            .faces
            .get(face)
            .and_then(|indices| indices.first())
        else {
            continue;
        };
        let Some(&vertex) = polyhedron.vertices.get(first) else {
            continue;
        };
        let plane_offset = normal[0] * vertex[0] + normal[1] * vertex[1] + normal[2] * vertex[2];
        let mut best: Option<(f64, f64, usize)> = None;
        for (position, (unit, offset, _, _, _)) in vectors.iter().enumerate() {
            let cosine = normal[0] * unit[0] + normal[1] * unit[1] + normal[2] * unit[2];
            if cosine < 0.5 {
                continue;
            }
            let error = (plane_offset - offset).abs();
            let better = best.is_none_or(|(best_error, best_cosine, _)| {
                error < best_error - 1e-12
                    || ((error - best_error).abs() <= 1e-12 && cosine > best_cosine)
            });
            if better {
                best = Some((error, cosine, position));
            }
        }
        let Some((offset_error, _, position)) = best else {
            continue;
        };
        if offset_error > 1e-6 {
            continue;
        }
        let Some((_, _, other, image, distance)) = vectors.get(position) else {
            continue;
        };
        faces.push(VoronoiNeighbor {
            index: *other,
            image: *image,
            distance: *distance,
            area: polyhedron.face_area(face),
            solid_angle: if exact {
                polyhedron.face_solid_angle_exact(face, [0.0; 3])
            } else {
                polyhedron.face_solid_angle(face, centre)
            },
        });
    }
    faces.sort_by(|first, second| {
        second
            .solid_angle
            .partial_cmp(&first.solid_angle)
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| (first.index, first.image).cmp(&(second.index, second.image)))
    });
    let volume = polyhedron.volume();
    let mut edge_set = BTreeSet::new();
    for face in &polyhedron.faces {
        for (position, &first) in face.iter().enumerate() {
            let Some(&second) = face.get((position + 1) % face.len()) else {
                continue;
            };
            if first != second {
                edge_set.insert([first.min(second), first.max(second)]);
            }
        }
    }
    let covered: f64 = faces.iter().map(|face| face.solid_angle).sum();
    let closed = !exact || (covered - 4.0 * std::f64::consts::PI).abs() <= 1e-3;
    Ok(Some((
        VoronoiCell {
            index,
            volume,
            neighbors: faces,
            vertices: polyhedron.vertices,
            edges: edge_set.into_iter().collect(),
        },
        closed,
    )))
}

fn p1_to_structure(p1: &crate::P1Cell) -> Result<Structure, Error> {
    let mut builder = crate::StructureBuilder::new("p1", p1.lattice);
    for atom in &p1.atoms {
        builder = builder.site(
            crate::Site::new(atom.label.clone(), &atom.element, atom.frac)?
                .with_occupancy(atom.occupancy)?,
        );
    }
    builder.build()
}
