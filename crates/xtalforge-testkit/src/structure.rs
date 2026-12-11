//! Periodic structure comparison (Task 24.0.3).
//!
//! The comparator accepts the same lattice basis up to a rotation of the
//! Cartesian frame, any rigid translation and any atom permutation. It
//! compares the metric tensor (invariant under rotation), then searches the
//! translations that align the first atom with an atom of the same element.
//! A different lattice choice (primitive vs conventional, supercell) must be
//! reduced by the caller first; the message says so when the metric differs.

use std::collections::BTreeMap;

/// One atom in fractional coordinates.
#[derive(Debug, Clone, PartialEq)]
pub struct PeriodicAtom {
    /// Element symbol.
    pub element: String,
    /// Fractional coordinates; any real value, wrapped internally.
    pub frac: [f64; 3],
}

impl PeriodicAtom {
    /// Creates an atom.
    #[must_use]
    pub fn new(element: impl Into<String>, frac: [f64; 3]) -> Self {
        Self {
            element: element.into(),
            frac,
        }
    }
}

/// A periodic structure for comparison.
#[derive(Debug, Clone)]
pub struct PeriodicStructure {
    cell: [[f64; 3]; 3],
    atoms: Vec<PeriodicAtom>,
}

impl PeriodicStructure {
    /// Creates a structure and rejects non-finite values and singular cells.
    ///
    /// # Errors
    ///
    /// Returns a message when a coordinate is not finite or the cell volume
    /// is below `1e-10`.
    pub fn new(cell: [[f64; 3]; 3], atoms: Vec<PeriodicAtom>) -> Result<Self, String> {
        for row in cell {
            if row.iter().any(|value| !value.is_finite()) {
                return Err("cell contains a non-finite value".to_owned());
            }
        }
        for atom in &atoms {
            if atom.frac.iter().any(|value| !value.is_finite()) {
                return Err(format!("atom {} has a non-finite coordinate", atom.element));
            }
        }
        let volume = determinant(cell).abs();
        if volume < 1e-10 {
            return Err(format!("cell volume {volume} is singular"));
        }
        Ok(Self { cell, atoms })
    }

    /// The three lattice vectors as rows.
    #[must_use]
    pub fn cell(&self) -> &[[f64; 3]; 3] {
        &self.cell
    }

    /// The atoms.
    #[must_use]
    pub fn atoms(&self) -> &[PeriodicAtom] {
        &self.atoms
    }

    fn metric(&self) -> [[f64; 3]; 3] {
        let mut metric = [[0.0; 3]; 3];
        for (i, row) in self.cell.iter().enumerate() {
            for (j, other) in self.cell.iter().enumerate() {
                metric[i][j] = row.iter().zip(other).map(|(a, b)| a * b).sum();
            }
        }
        metric
    }

    fn cartesian_delta(&self, a: [f64; 3], b: [f64; 3], shift: [f64; 3]) -> f64 {
        let mut delta = [0.0; 3];
        for i in 0..3 {
            let mut value = a[i] - b[i] - shift[i];
            value -= value.round();
            delta[i] = value;
        }
        let mut sum = 0.0;
        for row in self.cell {
            let mut component = 0.0;
            for k in 0..3 {
                component += delta[k] * row[k];
            }
            sum += component * component;
        }
        sum.sqrt()
    }
}

fn determinant(cell: [[f64; 3]; 3]) -> f64 {
    cell[0][0] * (cell[1][1] * cell[2][2] - cell[1][2] * cell[2][1])
        - cell[0][1] * (cell[1][0] * cell[2][2] - cell[1][2] * cell[2][0])
        + cell[0][2] * (cell[1][0] * cell[2][1] - cell[1][1] * cell[2][0])
}

/// Tolerances for [`compare_structures`].
#[derive(Debug, Clone, Copy)]
pub struct StructureTolerance {
    /// Relative tolerance on the metric-tensor components (rotation invariant).
    pub lattice: f64,
    /// Position tolerance in Angstrom after the best translation.
    pub position: f64,
}

impl Default for StructureTolerance {
    fn default() -> Self {
        Self {
            lattice: 1e-9,
            position: 1e-5,
        }
    }
}

/// Result of a successful structure comparison.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StructureComparison {
    /// Largest periodic Cartesian displacement after matching, in Angstrom.
    pub max_displacement: f64,
    /// Translation that maps the second structure onto the first, fractional.
    pub translation: [f64; 3],
}

/// Compares two structures up to translation and atom permutation.
///
/// # Errors
///
/// Returns a readable message when the atom counts, the composition, the
/// metric tensor or a position differ beyond the tolerance.
pub fn compare_structures(
    a: &PeriodicStructure,
    b: &PeriodicStructure,
    tolerance: &StructureTolerance,
) -> Result<StructureComparison, String> {
    if a.atoms.len() != b.atoms.len() {
        return Err(format!(
            "atom count differs: {} vs {}",
            a.atoms.len(),
            b.atoms.len()
        ));
    }
    let composition_a = composition(a);
    let composition_b = composition(b);
    if composition_a != composition_b {
        return Err(format!(
            "composition differs: {composition_a:?} vs {composition_b:?}"
        ));
    }
    let metric_a = a.metric();
    let metric_b = b.metric();
    let mut scale = 0.0_f64;
    for (row_a, row_b) in metric_a.iter().zip(&metric_b) {
        for (value_a, value_b) in row_a.iter().zip(row_b) {
            scale = scale.max(value_a.abs()).max(value_b.abs());
        }
    }
    let scale = scale.max(1.0);
    for (i, row_a) in metric_a.iter().enumerate() {
        for (j, value_a) in row_a.iter().enumerate() {
            let difference = (value_a - metric_b[i][j]).abs();
            if difference > tolerance.lattice * scale {
                return Err(format!(
                    "metric tensor [{i}][{j}] differs by {difference:.3e} (tolerance {:.3e}); \
                     reduce both structures to the same basis first",
                    tolerance.lattice * scale
                ));
            }
        }
    }
    let Some(first) = a.atoms.first() else {
        return Ok(StructureComparison {
            max_displacement: 0.0,
            translation: [0.0; 3],
        });
    };
    let mut best: Option<StructureComparison> = None;
    for candidate in &b.atoms {
        if candidate.element != first.element {
            continue;
        }
        let shift = [
            first.frac[0] - candidate.frac[0],
            first.frac[1] - candidate.frac[1],
            first.frac[2] - candidate.frac[2],
        ];
        if let Some(max_displacement) = match_with_shift(a, b, shift, tolerance.position) {
            let comparison = StructureComparison {
                max_displacement,
                translation: shift,
            };
            if best.is_none_or(|current| comparison.max_displacement < current.max_displacement) {
                best = Some(comparison);
            }
            if max_displacement <= tolerance.position {
                return Ok(comparison);
            }
        }
    }
    match best {
        Some(comparison) => Err(format!(
            "positions differ: largest displacement {:.3e} A exceeds the tolerance {:.3e} A",
            comparison.max_displacement, tolerance.position
        )),
        None => Err("no translation aligns the first atom with the same species".to_owned()),
    }
}

fn composition(structure: &PeriodicStructure) -> BTreeMap<&str, usize> {
    let mut counts = BTreeMap::new();
    for atom in &structure.atoms {
        *counts.entry(atom.element.as_str()).or_insert(0) += 1;
    }
    counts
}

fn match_with_shift(
    a: &PeriodicStructure,
    b: &PeriodicStructure,
    shift: [f64; 3],
    _tolerance: f64,
) -> Option<f64> {
    let mut used = vec![false; b.atoms.len()];
    let mut worst = 0.0_f64;
    for atom in &a.atoms {
        let mut best: Option<(usize, f64)> = None;
        for (index, other) in b.atoms.iter().enumerate() {
            if used[index] || other.element != atom.element {
                continue;
            }
            let distance = a.cartesian_delta(atom.frac, other.frac, shift);
            if best.is_none_or(|(_, current)| distance < current) {
                best = Some((index, distance));
            }
        }
        let (index, distance) = best?;
        used[index] = true;
        worst = worst.max(distance);
    }
    if used.iter().all(|value| *value) {
        Some(worst)
    } else {
        None
    }
}

/// Fails the calling test unless the structures are equal within the tolerance.
pub fn assert_structures_equal(
    a: &PeriodicStructure,
    b: &PeriodicStructure,
    tolerance: &StructureTolerance,
) {
    match compare_structures(a, b, tolerance) {
        Ok(_) => {}
        Err(message) => crate::fail(message),
    }
}
