//! Marching cubes for scalar grids (Task 5.4, validated in Task 24.9.5).

#![allow(clippy::indexing_slicing)] // fixed lookup tables and bounded grid loops

use serde::{Deserialize, Serialize};
use xtalforge_core::Error;
use xtalforge_io::grid::Grid3;

/// Classic marching-cubes triangle table (256 cases x 16 int8 entries).
///
/// Derived from scikit-image 0.26.0 `_marching_cubes_lewiner_luts.CASESCLASSIC`
/// (BSD-3-Clause); see `data/README.md` and `THIRD_PARTY.md`.
const TRIANGLES: &[u8; 4096] = include_bytes!("../data/marching_cubes_tri.bin");

/// Cube corners in the order of the classic marching-cubes table.
const CORNERS: [(usize, usize, usize); 8] = [
    (0, 0, 0),
    (1, 0, 0),
    (1, 1, 0),
    (0, 1, 0),
    (0, 0, 1),
    (1, 0, 1),
    (1, 1, 1),
    (0, 1, 1),
];

/// The twelve cube edges as corner pairs.
const EDGES: [(usize, usize); 12] = [
    (0, 1),
    (1, 2),
    (2, 3),
    (3, 0),
    (4, 5),
    (5, 6),
    (6, 7),
    (7, 4),
    (0, 4),
    (1, 5),
    (2, 6),
    (3, 7),
];

/// A triangle mesh in Cartesian coordinates.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TriangleMesh {
    /// Vertices in Angstrom.
    pub vertices: Vec<[f64; 3]>,
    /// Triangles as vertex index triples.
    pub triangles: Vec<[usize; 3]>,
}

impl TriangleMesh {
    /// Number of triangles.
    #[must_use]
    pub fn len(&self) -> usize {
        self.triangles.len()
    }

    /// Whether the mesh is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.triangles.is_empty()
    }
}

/// Extracts an isosurface with marching cubes.
///
/// Each grid cell uses the classic 256-case triangle table with linear edge
/// interpolation. Every emitted triangle has its own three vertices, in the
/// same layout as the earlier marching-tetrahedra extractor. Values equal to
/// the isovalue count as outside the surface.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a non-finite isovalue or a grid with
/// fewer than two samples along an axis.
pub fn isosurface(grid: &Grid3, isovalue: f64) -> Result<TriangleMesh, Error> {
    if !isovalue.is_finite() {
        return Err(Error::InvalidInput("isovalue must be finite".to_owned()));
    }
    if grid.shape.iter().any(|value| *value < 2) {
        return Err(Error::InvalidInput(
            "an isosurface needs at least two samples per axis".to_owned(),
        ));
    }
    let mut mesh = TriangleMesh {
        vertices: Vec::new(),
        triangles: Vec::new(),
    };
    for z in 0..grid.shape[2] - 1 {
        for y in 0..grid.shape[1] - 1 {
            for x in 0..grid.shape[0] - 1 {
                cell_triangles(grid, [x, y, z], isovalue, &mut mesh)?;
            }
        }
    }
    Ok(mesh)
}

fn cell_triangles(
    grid: &Grid3,
    cell: [usize; 3],
    isovalue: f64,
    mesh: &mut TriangleMesh,
) -> Result<(), Error> {
    let mut corners = [(0usize, 0usize, 0usize); 8];
    let mut values = [0.0_f64; 8];
    for (index, offset) in CORNERS.iter().enumerate() {
        let corner = (cell[0] + offset.0, cell[1] + offset.1, cell[2] + offset.2);
        corners[index] = corner;
        values[index] = grid
            .get(corner.0, corner.1, corner.2)
            .ok_or_else(|| Error::InvalidInput("grid corner is out of range".to_owned()))?;
    }
    let mut pattern = 0usize;
    for (index, value) in values.iter().enumerate() {
        if *value > isovalue {
            pattern |= 1 << index;
        }
    }
    let row = &TRIANGLES[pattern * 16..pattern * 16 + 16];
    for entry in row.chunks_exact(3) {
        if entry[0] == 0xFF {
            break;
        }
        let mut crossing = [[0.0_f64; 3]; 3];
        for (slot, edge) in entry.iter().enumerate() {
            let edge = usize::from(*edge);
            let (start, end) = EDGES
                .get(edge)
                .copied()
                .ok_or_else(|| Error::InvalidInput("invalid marching-cubes edge".to_owned()))?;
            let start_corner = corners[start];
            let end_corner = corners[end];
            let start_point = grid.position(start_corner.0, start_corner.1, start_corner.2);
            let end_point = grid.position(end_corner.0, end_corner.1, end_corner.2);
            crossing[slot] =
                crossing_point(start_point, end_point, values[start], values[end], isovalue);
        }
        add_triangle(mesh, crossing[0], crossing[1], crossing[2]);
    }
    Ok(())
}

fn crossing_point(
    start: [f64; 3],
    end: [f64; 3],
    start_value: f64,
    end_value: f64,
    isovalue: f64,
) -> [f64; 3] {
    let span = end_value - start_value;
    let t = if span.abs() < 1e-12 {
        0.5
    } else {
        (isovalue - start_value) / span
    };
    [
        start[0] + t * (end[0] - start[0]),
        start[1] + t * (end[1] - start[1]),
        start[2] + t * (end[2] - start[2]),
    ]
}

fn add_triangle(mesh: &mut TriangleMesh, a: [f64; 3], b: [f64; 3], c: [f64; 3]) {
    let base = mesh.vertices.len();
    mesh.vertices.extend_from_slice(&[a, b, c]);
    mesh.triangles.push([base, base + 1, base + 2]);
}
