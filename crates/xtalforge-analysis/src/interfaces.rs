#![allow(clippy::indexing_slicing, clippy::needless_range_loop)] // fixed-size numeric kernels

//! Lattice matching and heterostructure stacking (Task 9.5.4).

use serde::{Deserialize, Serialize};

use xtalforge_core::{Error, Lattice, Site, Structure, StructureBuilder};

mod zsl;

/// One lattice match between two 2D cells.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct InterfaceMatch {
    /// Integer transformation of the film supercell in its own 2D basis.
    pub film_matrix: [[i32; 2]; 2],
    /// Integer transformation of the substrate supercell in its own 2D basis.
    pub substrate_matrix: [[i32; 2]; 2],
    /// Reduced film superlattice vectors in its local 2D plane, in Angstrom.
    pub film_vectors: [[f64; 2]; 2],
    /// Reduced substrate superlattice vectors in its local 2D plane, in Angstrom.
    pub substrate_vectors: [[f64; 2]; 2],
    /// Maximum absolute relative length mismatch, `|s|/|f| - 1`.
    pub strain: f64,
    /// Difference between the reduced cell angles in degrees.
    pub angle_mismatch: f64,
    /// Area of the matched cell in square Angstrom.
    pub area: f64,
}

/// Options for [`lattice_matches`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct InterfaceOptions {
    /// Maximum absolute transformation-matrix entry; `0` disables the bound.
    pub max_index: i32,
    /// Maximum area of the matched cell in square Angstrom.
    pub max_area: f64,
    /// Maximum relative area-ratio tolerance for candidate area multiples.
    pub area_ratio_tolerance: f64,
    /// Maximum absolute relative length mismatch.
    pub length_tolerance: f64,
    /// Maximum absolute angle mismatch in degrees.
    pub angle_tolerance: f64,
    /// Maximum absolute relative angle-ratio tolerance.
    pub angle_ratio_tolerance: f64,
}

impl Default for InterfaceOptions {
    fn default() -> Self {
        Self {
            max_index: 0,
            max_area: 400.0,
            area_ratio_tolerance: 0.09,
            length_tolerance: 0.03,
            angle_tolerance: 5.0,
            angle_ratio_tolerance: 0.01,
        }
    }
}

/// Suggests commensurate 2D supercells for a film on a substrate.
///
/// The two in-plane lattice vectors are the first two rows of each lattice.
/// The Zur and McGill algorithm is enumerated by area multiples, matching
/// pymatgen's `ZSLGenerator`: candidate supercells are reduced, matched on
/// length and angle ratios, and returned with their transformation matrices,
/// reduced vectors, areas and strains.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for invalid options or a degenerate
/// in-plane cell.
pub fn lattice_matches(
    film: &Structure,
    substrate: &Structure,
    options: &InterfaceOptions,
) -> Result<Vec<InterfaceMatch>, Error> {
    let film_vectors = in_plane(film.lattice())?;
    let substrate_vectors = in_plane(substrate.lattice())?;
    zsl::matches(film_vectors, substrate_vectors, options)
}

/// A stacked film/substrate heterostructure.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Heterostructure {
    /// Combined P1 structure.
    pub structure: Structure,
    /// In-plane strain applied to the film.
    pub strain: f64,
    /// Vacuum added above the film in Angstrom.
    pub vacuum: f64,
    /// Gap between the substrate and the film in Angstrom.
    pub gap: f64,
}

/// Stacks two slabs along the surface normal.
///
/// The substrate `a` and `b` define the combined cell; film atoms are mapped
/// onto that cell (which applies the in-plane strain) and placed `gap`
/// Angstrom above the highest substrate atom. `shift` is a fractional
/// translation of the film in the substrate plane.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an empty slab, a negative gap or
/// vacuum, or a builder error.
pub fn stack_slabs(
    film: &Structure,
    substrate: &Structure,
    gap: f64,
    shift: [f64; 3],
    vacuum: f64,
) -> Result<Heterostructure, Error> {
    if !gap.is_finite() || gap < 0.0 {
        return Err(Error::InvalidInput(
            "the interface gap must be non-negative and finite".to_owned(),
        ));
    }
    if !vacuum.is_finite() || vacuum < 0.0 {
        return Err(Error::InvalidInput(
            "the interface vacuum must be non-negative and finite".to_owned(),
        ));
    }
    if !shift.iter().all(|value| value.is_finite()) {
        return Err(Error::InvalidInput(
            "the interface shift must be finite".to_owned(),
        ));
    }
    let substrate_p1 = substrate.p1()?;
    let film_p1 = film.p1()?;
    if substrate_p1.atoms.is_empty() || film_p1.atoms.is_empty() {
        return Err(Error::InvalidInput(
            "the interface needs two non-empty slabs".to_owned(),
        ));
    }
    let substrate_matrix = substrate_p1.lattice.matrix();
    let film_matrix = film_p1.lattice.matrix();
    let normal = substrate_p1.lattice.plane_normal([0.0, 0.0, 1.0])?;
    let film_normal = film_p1.lattice.plane_normal([0.0, 0.0, 1.0])?;
    let substrate_coords = substrate_p1
        .atoms
        .iter()
        .map(|atom| {
            plane_coordinates(
                &substrate_p1.lattice,
                substrate_p1.lattice.to_cart(atom.frac),
                normal,
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    let film_coords = film_p1
        .atoms
        .iter()
        .map(|atom| {
            plane_coordinates(
                &film_p1.lattice,
                film_p1.lattice.to_cart(atom.frac),
                film_normal,
            )
        })
        .collect::<Result<Vec<_>, _>>()?;
    let substrate_min = substrate_coords
        .iter()
        .map(|(_, height)| *height)
        .fold(f64::INFINITY, f64::min);
    let substrate_max = substrate_coords
        .iter()
        .map(|(_, height)| *height)
        .fold(f64::NEG_INFINITY, f64::max);
    let film_min = film_coords
        .iter()
        .map(|(_, height)| *height)
        .fold(f64::INFINITY, f64::min);
    let film_max = film_coords
        .iter()
        .map(|(_, height)| *height)
        .fold(f64::NEG_INFINITY, f64::max);
    let substrate_height = substrate_max - substrate_min;
    let film_height = film_max - film_min;
    let total = substrate_height + gap + film_height + vacuum;
    if total <= 1e-12 || !total.is_finite() {
        return Err(Error::InvalidInput(
            "the stacked cell has no height".to_owned(),
        ));
    }
    let in_plane_a = substrate_matrix[0];
    let in_plane_b = substrate_matrix[1];
    let c_vector = [normal[0] * total, normal[1] * total, normal[2] * total];
    let lattice = Lattice::new([in_plane_a, in_plane_b, c_vector])?;
    let mut builder = StructureBuilder::new("interface", lattice);
    for (atom, (in_plane, height)) in substrate_p1.atoms.iter().zip(&substrate_coords) {
        let frac = Lattice::wrap([in_plane[0], in_plane[1], (height - substrate_min) / total]);
        builder = builder.site(
            Site::new(atom.label.clone(), &atom.element, frac)?.with_occupancy(atom.occupancy)?,
        );
    }
    let film_offset = substrate_height + gap;
    for (atom, (in_plane, height)) in film_p1.atoms.iter().zip(&film_coords) {
        let frac = Lattice::wrap([
            in_plane[0] + shift[0],
            in_plane[1] + shift[1],
            (film_offset + (height - film_min)) / total,
        ]);
        builder = builder.site(
            Site::new(atom.label.clone(), &atom.element, frac)?.with_occupancy(atom.occupancy)?,
        );
    }
    let substrate_lengths = [norm3(in_plane_a), norm3(in_plane_b)];
    let film_lengths = [norm3(film_matrix[0]), norm3(film_matrix[1])];
    let mut strain = 0.0_f64;
    for (film_length, substrate_length) in film_lengths.iter().zip(substrate_lengths.iter()) {
        if *substrate_length > 1e-9 {
            strain = strain.max(((film_length - substrate_length) / substrate_length).abs());
        }
    }
    Ok(Heterostructure {
        structure: builder.build()?,
        strain,
        vacuum,
        gap,
    })
}

fn in_plane(lattice: &Lattice) -> Result<[[f64; 3]; 2], Error> {
    let matrix = lattice.matrix();
    let a = matrix[0];
    let b = matrix[1];
    if norm3(a) < 1e-9 || norm3(b) < 1e-9 || norm3(cross3(a, b)) < 1e-12 {
        return Err(Error::InvalidInput(
            "the in-plane cell is degenerate".to_owned(),
        ));
    }
    Ok([a, b])
}

fn plane_coordinates(
    lattice: &Lattice,
    point: [f64; 3],
    normal: [f64; 3],
) -> Result<([f64; 2], f64), Error> {
    let matrix = lattice.matrix();
    let a = matrix[0];
    let b = matrix[1];
    let height = dot(point, normal);
    let plane = [
        point[0] - normal[0] * height,
        point[1] - normal[1] * height,
        point[2] - normal[2] * height,
    ];
    let aa = dot(a, a);
    let ab = dot(a, b);
    let bb = dot(b, b);
    let determinant = aa * bb - ab * ab;
    if determinant.abs() < 1e-18 {
        return Err(Error::InvalidInput(
            "the in-plane basis is degenerate".to_owned(),
        ));
    }
    let pa = dot(plane, a);
    let pb = dot(plane, b);
    let u = (pa * bb - pb * ab) / determinant;
    let v = (pb * aa - pa * ab) / determinant;
    Ok(([u, v], height))
}

fn cross3(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
}

fn norm3(vector: [f64; 3]) -> f64 {
    dot(vector, vector).sqrt()
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}
