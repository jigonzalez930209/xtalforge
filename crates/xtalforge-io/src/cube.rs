//! Gaussian cube volumetric data (Task 3.5.2).

#![allow(clippy::indexing_slicing)] // fixed-format parser, lengths checked above
use xtalforge_core::Error;

use crate::grid::Grid3;

/// Bohr radius in Angstrom.
pub const BOHR: f64 = 0.529_177_210_903;

/// Grid and atom centres read from a cube file.
pub type CubeData = (Grid3, Vec<(u8, [f64; 3])>);

/// Reads a Gaussian cube file.
///
/// A negative first voxel count means the voxel vectors are in Angstrom; the
/// origin and atom coordinates are always in Bohr. A negative atom count
/// carries one dataset-id line after the atoms, as Gaussian writes for orbital
/// cubes; only single-valued data is accepted. Cube values are stored with z
/// varying fastest in the file and transposed into the x-fastest [`Grid3`].
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for a short header, bad values, an
/// unsupported multi-value cube or a data count that does not match the grid
/// shape.
pub fn read_cube(text: &str) -> Result<CubeData, Error> {
    let mut lines = text.lines();
    let _comment_a = lines.next();
    let _comment_b = lines.next();
    let counts: Vec<f64> = lines
        .next()
        .unwrap_or("")
        .split_whitespace()
        .filter_map(|value| value.parse().ok())
        .collect();
    if counts.len() < 4 {
        return Err(Error::InvalidInput(
            "a cube header needs a negative or positive atom count and an origin".to_owned(),
        ));
    }
    let atom_count = counts[0];
    if !atom_count.is_finite() || atom_count.fract() != 0.0 {
        return Err(Error::InvalidInput(
            "a cube header atom count must be an integer".to_owned(),
        ));
    }
    let dataset_ids = atom_count < 0.0;
    if atom_count.abs() > text.len() as f64 {
        return Err(Error::InvalidInput(
            "a cube header atom count exceeds the input size".to_owned(),
        ));
    }
    let atoms = atom_count.abs() as usize;
    let values_per_point = counts.get(4).map_or(1, |value| *value as i64);
    if values_per_point != 1 {
        return Err(Error::InvalidInput(format!(
            "cube files with {values_per_point} values per point are not supported"
        )));
    }
    let mut origin = [0.0; 3];
    for axis in 0..3 {
        origin[axis] = counts[axis + 1] * BOHR;
    }
    let mut shape = [0usize; 3];
    let mut raw_step = [[0.0; 3]; 3];
    let mut negative = false;
    for (axis, row) in raw_step.iter_mut().enumerate() {
        let line = lines.next().unwrap_or("");
        let values: Vec<f64> = line
            .split_whitespace()
            .filter_map(|v| v.parse().ok())
            .collect();
        if values.len() < 4
            || !values[0].is_finite()
            || values[0].fract() != 0.0
            || values[0] == 0.0
            || values[0].abs() > text.len() as f64
        {
            return Err(Error::InvalidInput(
                "a cube voxel line needs a non-zero integer count and three steps".to_owned(),
            ));
        }
        if axis == 0 && values[0] < 0.0 {
            negative = true;
        }
        shape[axis] = values[0].abs() as usize;
        for (direction, value) in values.iter().skip(1).take(3).enumerate() {
            if let Some(slot) = row.get_mut(direction) {
                *slot = *value;
            }
        }
    }
    let unit = if negative { 1.0 } else { BOHR };
    let mut step = [[0.0; 3]; 3];
    for axis in 0..3 {
        for direction in 0..3 {
            step[axis][direction] = raw_step[axis][direction] * unit;
        }
    }
    let mut atoms_out = Vec::with_capacity(atoms);
    for _ in 0..atoms {
        let line = lines.next().unwrap_or("");
        let values: Vec<f64> = line
            .split_whitespace()
            .filter_map(|v| v.parse().ok())
            .collect();
        if values.len() < 5 {
            return Err(Error::InvalidInput(
                "a cube atom line is incomplete".to_owned(),
            ));
        }
        atoms_out.push((
            values[0] as u8,
            [values[2] * BOHR, values[3] * BOHR, values[4] * BOHR],
        ));
    }
    if dataset_ids {
        let _ = lines.next();
    }
    let expected = shape[0]
        .checked_mul(shape[1])
        .and_then(|value| value.checked_mul(shape[2]))
        .ok_or_else(|| Error::InvalidInput("cube grid shape overflows".to_owned()))?;
    if expected > text.len() {
        return Err(Error::InvalidInput(
            "a cube grid shape exceeds the input size".to_owned(),
        ));
    }
    let mut raw = Vec::with_capacity(expected);
    for line in lines {
        for value in line.split_whitespace() {
            if let Ok(number) = value.parse::<f64>() {
                raw.push(number);
            }
        }
    }
    if raw.len() != expected {
        return Err(Error::InvalidInput(format!(
            "cube has {} values for shape {shape:?}",
            raw.len()
        )));
    }
    let [nx, ny, nz] = shape;
    let mut data = vec![0.0; expected];
    for x in 0..nx {
        for y in 0..ny {
            for z in 0..nz {
                let file_index = (x * ny + y) * nz + z;
                let grid_index = (z * ny + y) * nx + x;
                data[grid_index] = raw[file_index];
            }
        }
    }
    let grid = Grid3::new(origin, step, shape, data, false)?;
    Ok((grid, atoms_out))
}

/// Writes a cube file from a grid and atom centres.
///
/// The file stores z varying fastest, as Gaussian cube files and ASE expect,
/// and prints 17 digits so every scalar round-trips bit for bit through a
/// parser.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] when the header cannot be represented.
pub fn write_cube(grid: &Grid3, atoms: &[(u8, [f64; 3])]) -> Result<String, Error> {
    if !grid.origin.iter().all(|value| value.is_finite()) {
        return Err(Error::InvalidInput("grid origin is not finite".to_owned()));
    }
    let mut out = String::new();
    out.push_str("xtalforge cube\n");
    out.push_str("OUTER LOOP: X, MIDDLE LOOP: Y, INNER LOOP: Z\n");
    out.push_str(&format!(
        "{:5} {:12.6} {:12.6} {:12.6}\n",
        atoms.len(),
        grid.origin[0] / BOHR,
        grid.origin[1] / BOHR,
        grid.origin[2] / BOHR
    ));
    for axis in 0..3 {
        out.push_str(&format!(
            "{:5} {:12.6} {:12.6} {:12.6}\n",
            grid.shape[axis],
            grid.step[axis][0] / BOHR,
            grid.step[axis][1] / BOHR,
            grid.step[axis][2] / BOHR
        ));
    }
    for (z, point) in atoms {
        out.push_str(&format!(
            "{:5} {:12.6} {:12.6} {:12.6} {:12.6}\n",
            z,
            f64::from(*z),
            point[0] / BOHR,
            point[1] / BOHR,
            point[2] / BOHR
        ));
    }
    let [nx, ny, nz] = grid.shape;
    let mut count = 0usize;
    for x in 0..nx {
        for y in 0..ny {
            for z in 0..nz {
                let value = grid
                    .get(x, y, z)
                    .ok_or_else(|| Error::InvalidInput("grid value is missing".to_owned()))?;
                if count.is_multiple_of(6) {
                    if count != 0 {
                        out.push('\n');
                    }
                } else {
                    out.push(' ');
                }
                out.push_str(&format!("{value:.17e}"));
                count += 1;
            }
        }
    }
    out.push('\n');
    Ok(out)
}
