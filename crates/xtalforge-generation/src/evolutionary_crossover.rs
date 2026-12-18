//! Cut-and-splice crossover for the evolutionary search.

use xtalforge_core::{Error, Site, Structure, StructureBuilder};

use crate::rng::SplitMix64;

pub(crate) fn crossover(
    first: &Structure,
    second: &Structure,
    rng: &mut SplitMix64,
) -> Result<Structure, Error> {
    let first_p1 = first.p1()?;
    let second_p1 = second.p1()?;
    let count = first_p1.atoms.len().min(second_p1.atoms.len());
    let normal = normalize([
        rng.range(-1.0, 1.0),
        rng.range(-1.0, 1.0),
        rng.range(-1.0, 1.0),
    ]);
    let offset = rng.range(-0.5, 0.5);
    let split = count / 2;
    let first_atoms = first_p1.atoms.clone();
    let second_atoms = second_p1.atoms.clone();
    // Translate both parents so their centroids coincide at the cell centre.
    // A rigid translation leaves a periodic crystal unchanged and keeps the
    // cut halves of a cluster or molecule spatially together.
    let centre = |points: &[[f64; 3]]| -> [f64; 3] {
        let mut sum = [0.0; 3];
        for point in points {
            for (slot, value) in sum.iter_mut().zip(point) {
                *slot += *value;
            }
        }
        let n = points.len().max(1) as f64;
        [sum[0] / n, sum[1] / n, sum[2] / n]
    };
    let first_frac: Vec<[f64; 3]> = first_atoms.iter().map(|atom| atom.frac).collect();
    let second_frac: Vec<[f64; 3]> = second_atoms
        .iter()
        .map(|atom| {
            let cart = second_p1.lattice.to_cart(atom.frac);
            first_p1.lattice.to_frac(cart)
        })
        .collect();
    let first_centre = centre(&first_frac);
    let second_centre = centre(&second_frac);
    let recenter = |points: &[[f64; 3]], middle: [f64; 3]| -> Vec<[f64; 3]> {
        points
            .iter()
            .map(|point| {
                crate::geometry::wrap([
                    point[0] - middle[0] + 0.5,
                    point[1] - middle[1] + 0.5,
                    point[2] - middle[2] + 0.5,
                ])
            })
            .collect()
    };
    let first_centered = recenter(&first_frac, first_centre);
    let second_centered = recenter(&second_frac, second_centre);
    let mut first_order: Vec<usize> = (0..first_atoms.len()).collect();
    first_order.sort_by(|&left, &right| {
        let left_frac = first_centered.get(left).copied().unwrap_or([0.0; 3]);
        let right_frac = first_centered.get(right).copied().unwrap_or([0.0; 3]);
        signed_distance(left_frac, normal, offset)
            .total_cmp(&signed_distance(right_frac, normal, offset))
    });
    let mut second_order: Vec<usize> = (0..second_atoms.len()).collect();
    second_order.sort_by(|&left, &right| {
        let left_frac = second_centered.get(left).copied().unwrap_or([0.0; 3]);
        let right_frac = second_centered.get(right).copied().unwrap_or([0.0; 3]);
        signed_distance(left_frac, normal, offset)
            .total_cmp(&signed_distance(right_frac, normal, offset))
    });
    let mut builder = StructureBuilder::new("crossover", first_p1.lattice);
    let mut label = 0usize;
    for &index in first_order.iter().take(split) {
        let Some(atom) = first_atoms.get(index) else {
            continue;
        };
        let frac = first_centered.get(index).copied().unwrap_or(atom.frac);
        label += 1;
        builder = builder.site(Site::new(
            format!("{}{label}", atom.element),
            &atom.element,
            frac,
        )?);
    }
    for &index in second_order.iter().skip(split).take(count - split) {
        let Some(atom) = second_atoms.get(index) else {
            continue;
        };
        let frac = second_centered.get(index).copied().unwrap_or(atom.frac);
        label += 1;
        builder = builder.site(Site::new(
            format!("{}{label}", atom.element),
            &atom.element,
            frac,
        )?);
    }
    builder.build()
}

fn signed_distance(frac: [f64; 3], normal: [f64; 3], offset: f64) -> f64 {
    normal[0] * (frac[0] - offset) + normal[1] * (frac[1] - offset) + normal[2] * (frac[2] - offset)
}

fn normalize([x, y, z]: [f64; 3]) -> [f64; 3] {
    let norm = (x * x + y * y + z * z).sqrt();
    if norm < 1e-9 {
        [1.0, 0.0, 0.0]
    } else {
        [x / norm, y / norm, z / norm]
    }
}
