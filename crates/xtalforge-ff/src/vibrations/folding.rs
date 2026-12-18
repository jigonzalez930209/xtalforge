//! Supercell force-constant folding onto the primitive cell.
//!
//! Each supercell Hessian block is distributed over every shortest periodic
//! image under the supercell lattice, matching phonopy's shortest-vector
//! convention. Even supercells therefore split a boundary block equally
//! between the opposite images instead of folding it onto one side.

use std::collections::BTreeMap;

use xtalforge_core::{Lattice, P1Cell, Structure, element_info};

use crate::Error;
use crate::calculator::Calculator;

use super::hessian::{HessianOptions, hessian};

type Block = [[f64; 3]; 3];
type BlockMap = BTreeMap<[i32; 3], Block>;
type BlockGrid = Vec<Vec<BlockMap>>;

/// Distance tolerance for equivalent shortest images, in Angstrom.
const IMAGE_TOLERANCE: f64 = 1e-5;

/// Force constants folded onto the primitive cell.
#[derive(Debug, Clone)]
pub(crate) struct ForceConstants {
    pub(crate) n_prim: usize,
    pub(crate) blocks: BlockGrid,
    pub(crate) masses: Vec<f64>,
}

pub(crate) fn force_constants(
    calculator: &dyn Calculator,
    structure: &Structure,
    repeats: [u32; 3],
    options: &HessianOptions,
) -> Result<ForceConstants, Error> {
    let [na, nb, nc] = repeats;
    if na == 0 || nb == 0 || nc == 0 {
        return Err(Error::InvalidInput(
            "phonon supercell repeats must be positive".to_owned(),
        ));
    }
    let primitive = structure.p1()?;
    let supercell = structure.supercell(na, nb, nc)?;
    let hessian = hessian(calculator, &supercell, options)?;
    let mapping = map_supercell(&primitive, &supercell, repeats)?;
    let cells = na as usize * nb as usize * nc as usize;
    let n = primitive.atoms.len();
    let mut blocks: BlockGrid = vec![vec![BTreeMap::new(); n]; n];
    for (i, (p, first)) in mapping.iter().enumerate() {
        for (j, (q, second)) in mapping.iter().enumerate() {
            let relative = [
                second[0] - first[0],
                second[1] - first[1],
                second[2] - first[2],
            ];
            let shifts = shortest_shifts(&primitive, *p, *q, relative, repeats)?;
            let weight = 1.0 / (cells as f64 * shifts.len() as f64);
            let mut block = [[0.0; 3]; 3];
            for (alpha, row) in block.iter_mut().enumerate() {
                for (beta, cell) in row.iter_mut().enumerate() {
                    *cell = hessian.value(3 * i + alpha, 3 * j + beta).unwrap_or(0.0);
                }
            }
            for shift in shifts {
                if let Some(map) = blocks.get_mut(*p).and_then(|row| row.get_mut(*q)) {
                    let entry = map.entry(shift).or_insert([[0.0; 3]; 3]);
                    for (alpha, row) in entry.iter_mut().enumerate() {
                        for (beta, cell) in row.iter_mut().enumerate() {
                            let value = block
                                .get(alpha)
                                .and_then(|row| row.get(beta))
                                .copied()
                                .unwrap_or(0.0);
                            *cell += value * weight;
                        }
                    }
                }
            }
        }
    }
    symmetrize(&mut blocks);
    acoustic_sum_rule(&mut blocks);
    let mut masses = Vec::with_capacity(n);
    for atom in &primitive.atoms {
        masses.push(element_info(&atom.element)?.mass);
    }
    Ok(ForceConstants {
        n_prim: n,
        blocks,
        masses,
    })
}

/// Every primitive shift equivalent to `relative` whose interatomic distance is
/// minimal under the supercell periodicity.
fn shortest_shifts(
    primitive: &P1Cell,
    first: usize,
    second: usize,
    relative: [i32; 3],
    repeats: [u32; 3],
) -> Result<Vec<[i32; 3]>, Error> {
    let (Some(first_atom), Some(second_atom)) =
        (primitive.atoms.get(first), primitive.atoms.get(second))
    else {
        return Ok(vec![wrap_shift(relative, repeats)]);
    };
    let matrix = primitive.lattice.matrix();
    let cells = [
        f64::from(repeats[0]),
        f64::from(repeats[1]),
        f64::from(repeats[2]),
    ];
    let supercell_lattice = Lattice::new([
        [
            matrix[0][0] * cells[0],
            matrix[0][1] * cells[0],
            matrix[0][2] * cells[0],
        ],
        [
            matrix[1][0] * cells[1],
            matrix[1][1] * cells[1],
            matrix[1][2] * cells[1],
        ],
        [
            matrix[2][0] * cells[2],
            matrix[2][1] * cells[2],
            matrix[2][2] * cells[2],
        ],
    ])?;
    let super_delta = [
        (second_atom.frac[0] - first_atom.frac[0] + f64::from(relative[0])) / cells[0],
        (second_atom.frac[1] - first_atom.frac[1] + f64::from(relative[1])) / cells[1],
        (second_atom.frac[2] - first_atom.frac[2] + f64::from(relative[2])) / cells[2],
    ];
    let (_, best) = supercell_lattice.minimum_image(super_delta);
    let inverse = supercell_lattice.inverse();
    let inverse_norm = inverse
        .iter()
        .flatten()
        .map(|value| value * value)
        .sum::<f64>()
        .sqrt();
    let radius = (best + IMAGE_TOLERANCE) * inverse_norm;
    let ranges = super_delta.map(|value| {
        (
            (value - radius).floor() as i64,
            (value + radius).ceil() as i64,
        )
    });
    let mut shifts = Vec::new();
    for i in ranges[0].0..=ranges[0].1 {
        for j in ranges[1].0..=ranges[1].1 {
            for k in ranges[2].0..=ranges[2].1 {
                let residual = [
                    super_delta[0] - i as f64,
                    super_delta[1] - j as f64,
                    super_delta[2] - k as f64,
                ];
                let cart = supercell_lattice.to_cart(residual);
                let distance = (cart[0] * cart[0] + cart[1] * cart[1] + cart[2] * cart[2]).sqrt();
                if distance <= best + IMAGE_TOLERANCE {
                    let shift = [
                        relative[0] - repeats[0] as i32 * i as i32,
                        relative[1] - repeats[1] as i32 * j as i32,
                        relative[2] - repeats[2] as i32 * k as i32,
                    ];
                    if !shifts.contains(&shift) {
                        shifts.push(shift);
                    }
                }
            }
        }
    }
    if shifts.is_empty() {
        shifts.push(wrap_shift(relative, repeats));
    }
    shifts.sort_unstable();
    Ok(shifts)
}

fn map_supercell(
    primitive: &P1Cell,
    supercell: &Structure,
    repeats: [u32; 3],
) -> Result<Vec<(usize, [i32; 3])>, Error> {
    let [na, nb, nc] = repeats;
    let matrix = [
        [f64::from(na), 0.0, 0.0],
        [0.0, f64::from(nb), 0.0],
        [0.0, 0.0, f64::from(nc)],
    ];
    let mut mapping = Vec::with_capacity(supercell.sites().len());
    for site in supercell.sites() {
        let frac = multiply_row(site.frac(), matrix);
        let mut best: Option<(f64, usize)> = None;
        for (index, atom) in primitive.atoms.iter().enumerate() {
            let distance = primitive.lattice.distance(frac, atom.frac);
            if best.is_none_or(|(value, _)| distance < value) {
                best = Some((distance, index));
            }
        }
        let Some((distance, index)) = best else {
            return Err(Error::InvalidInput(
                "phonon supercell has no primitive atom".to_owned(),
            ));
        };
        if distance > 1e-3 {
            return Err(Error::InvalidInput(
                "phonon supercell atom does not map to the primitive cell".to_owned(),
            ));
        }
        let atom = primitive
            .atoms
            .get(index)
            .ok_or_else(|| Error::InvalidInput("primitive index out of range".to_owned()))?;
        let shift = [
            (frac[0] - atom.frac[0]).round() as i32,
            (frac[1] - atom.frac[1]).round() as i32,
            (frac[2] - atom.frac[2]).round() as i32,
        ];
        mapping.push((index, shift));
    }
    Ok(mapping)
}

fn symmetrize(blocks: &mut BlockGrid) {
    let n = blocks.len();
    let mut updates = Vec::new();
    for p in 0..n {
        for q in 0..n {
            let Some(map) = blocks.get(p).and_then(|row| row.get(q)) else {
                continue;
            };
            for (shift, block) in map {
                let opposite = [-shift[0], -shift[1], -shift[2]];
                let other = blocks
                    .get(q)
                    .and_then(|row| row.get(p))
                    .and_then(|map| map.get(&opposite))
                    .copied()
                    .unwrap_or([[0.0; 3]; 3]);
                let other = transpose(other);
                let mut average = [[0.0; 3]; 3];
                for (alpha, row) in average.iter_mut().enumerate() {
                    for (beta, cell) in row.iter_mut().enumerate() {
                        let first = block
                            .get(alpha)
                            .and_then(|row| row.get(beta))
                            .copied()
                            .unwrap_or(0.0);
                        let second = other
                            .get(alpha)
                            .and_then(|row| row.get(beta))
                            .copied()
                            .unwrap_or(0.0);
                        *cell = 0.5 * (first + second);
                    }
                }
                updates.push((p, q, *shift, opposite, average));
            }
        }
    }
    for (p, q, shift, opposite, average) in updates {
        if let Some(map) = blocks.get_mut(p).and_then(|row| row.get_mut(q)) {
            map.insert(shift, average);
            map.insert(opposite, transpose(average));
        }
    }
}

fn acoustic_sum_rule(blocks: &mut BlockGrid) {
    let n = blocks.len();
    for p in 0..n {
        let mut total = [[0.0; 3]; 3];
        if let Some(row) = blocks.get(p) {
            for map in row {
                for block in map.values() {
                    for (alpha, row) in block.iter().enumerate() {
                        for (beta, value) in row.iter().enumerate() {
                            if let Some(cell) =
                                total.get_mut(alpha).and_then(|row| row.get_mut(beta))
                            {
                                *cell += value;
                            }
                        }
                    }
                }
            }
        }
        if let Some(map) = blocks.get_mut(p).and_then(|row| row.get_mut(p)) {
            let onsite = map.entry([0, 0, 0]).or_insert([[0.0; 3]; 3]);
            for (alpha, row) in onsite.iter_mut().enumerate() {
                for (beta, cell) in row.iter_mut().enumerate() {
                    *cell -= total
                        .get(alpha)
                        .and_then(|row| row.get(beta))
                        .copied()
                        .unwrap_or(0.0);
                }
            }
        }
    }
}

fn transpose(block: Block) -> Block {
    let mut out = [[0.0; 3]; 3];
    for (alpha, row) in out.iter_mut().enumerate() {
        for (beta, cell) in row.iter_mut().enumerate() {
            *cell = block
                .get(beta)
                .and_then(|row| row.get(alpha))
                .copied()
                .unwrap_or(0.0);
        }
    }
    out
}

fn multiply_row(vector: [f64; 3], matrix: [[f64; 3]; 3]) -> [f64; 3] {
    let [x, y, z] = vector;
    let [[a, b, c], [d, e, f], [g, h, i]] = matrix;
    [
        x * a + y * d + z * g,
        x * b + y * e + z * h,
        x * c + y * f + z * i,
    ]
}

fn wrap_shift(mut shift: [i32; 3], repeats: [u32; 3]) -> [i32; 3] {
    for (value, count) in shift.iter_mut().zip(repeats) {
        let count = count as i32;
        if count > 1 {
            *value = value.rem_euclid(count);
            if *value > count / 2 {
                *value -= count;
            }
        }
    }
    shift
}
