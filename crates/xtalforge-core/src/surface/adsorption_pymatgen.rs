//! Delaunay adsorption-site search matching pymatgen's AdsorbateSiteFinder.
//!
//! The site network is built on a 5x5 supercell of the surface layer, reduced
//! with periodic near-duplicate and slab-symmetry filters, then shifted by the
//! adsorption distance along the surface normal.

use super::adsorption_delaunay::triangulate;
use super::adsorption_symmetry::operations;
use super::sites::{AdsorptionKind, AdsorptionSite};
use crate::polyhedron_helpers::{add, cross, dot, norm, normalize, subtract};
use crate::{Error, Lattice, SymOp};

const SURFACE_HEIGHT: f64 = 0.9;
const XY_TOLERANCE: f64 = 0.05;
const SYMMETRY_SYMPREC: f64 = 0.1;
const ADSORBATE_DISTANCE: f64 = 2.0;
const OBTUSE_COSINE: f64 = 1e-5;
const MESH_REPEAT: usize = 5;

struct SurfaceSite {
    atom: usize,
    cart: [f64; 3],
}

#[derive(Clone, Copy)]
struct MeshSite {
    atom: usize,
    cart: [f64; 3],
}

#[derive(Clone)]
struct Candidate {
    base: [f64; 3],
    atoms: Vec<usize>,
}

pub(crate) fn find(slab: &crate::Structure, tolerance: f64) -> Result<Vec<AdsorptionSite>, Error> {
    let p1 = slab.p1()?;
    if p1.atoms.is_empty() {
        return Err(Error::InvalidInput("the slab has no atoms".to_owned()));
    }
    let lattice = p1.lattice;
    let matrix = lattice.matrix();
    let mvec = normalize(cross(matrix[0], matrix[1]));
    if norm(mvec) < 1e-12 {
        return Err(Error::InvalidInput(
            "the slab has no surface normal".to_owned(),
        ));
    }
    let surface_sites = surface_sites(&p1, mvec)?;
    if surface_sites.is_empty() {
        return Err(Error::InvalidInput(
            "the slab has no surface sites".to_owned(),
        ));
    }
    let mesh = extended_mesh(&surface_sites, &lattice);
    let new_x = normalize(matrix[0]);
    let new_y = normalize(cross(mvec, new_x));
    let projected: Vec<[f64; 2]> = mesh
        .iter()
        .map(|site| [dot(site.cart, new_x), dot(site.cart, new_y)])
        .collect();
    let triangles = triangulate(&projected);
    let (bridge_raw, hollow_raw) = site_ensembles(&mesh, &triangles);
    let top_raw: Vec<Candidate> = surface_sites
        .iter()
        .map(|site| Candidate {
            base: site.cart,
            atoms: vec![site.atom],
        })
        .collect();
    let ops = operations(slab, SYMMETRY_SYMPREC)?;
    let mut result = Vec::new();
    append_kind(
        &mut result,
        AdsorptionKind::Top,
        top_raw,
        false,
        &lattice,
        &ops,
        tolerance,
        mvec,
    );
    append_kind(
        &mut result,
        AdsorptionKind::Bridge,
        bridge_raw,
        true,
        &lattice,
        &ops,
        tolerance,
        mvec,
    );
    append_kind(
        &mut result,
        AdsorptionKind::Hollow,
        hollow_raw,
        true,
        &lattice,
        &ops,
        tolerance,
        mvec,
    );
    Ok(result)
}

fn surface_sites(p1: &crate::P1Cell, mvec: [f64; 3]) -> Result<Vec<SurfaceSite>, Error> {
    let lattice = p1.lattice;
    let cart: Vec<[f64; 3]> = p1
        .atoms
        .iter()
        .map(|atom| lattice.to_cart(atom.frac))
        .collect();
    let projections: Vec<f64> = cart.iter().map(|point| dot(*point, mvec)).collect();
    let max_projection = projections
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let mut order: Vec<usize> = (0..p1.atoms.len())
        .filter(|index| projections[*index] - max_projection >= -SURFACE_HEIGHT)
        .collect();
    order.sort_by(|first, second| {
        projections[*second]
            .partial_cmp(&projections[*first])
            .unwrap_or(std::cmp::Ordering::Equal)
            .then_with(|| first.cmp(second))
    });
    let mut selected = Vec::new();
    let mut perpendicular_fracs: Vec<[f64; 3]> = Vec::new();
    for index in order {
        let Some(&position) = cart.get(index) else {
            continue;
        };
        let perpendicular = subtract(position, scale(mvec, dot(position, mvec)));
        let perpendicular_frac = lattice.to_frac(perpendicular);
        if perpendicular_fracs
            .iter()
            .any(|existing| frac_close(*existing, perpendicular_frac, XY_TOLERANCE))
        {
            continue;
        }
        perpendicular_fracs.push(perpendicular_frac);
        if p1.atoms.get(index).is_some() {
            selected.push(SurfaceSite {
                atom: index,
                cart: position,
            });
        }
    }
    Ok(selected)
}

fn extended_mesh(surface_sites: &[SurfaceSite], lattice: &Lattice) -> Vec<MeshSite> {
    let matrix = lattice.matrix();
    let mut mesh = Vec::with_capacity(surface_sites.len() * MESH_REPEAT * MESH_REPEAT);
    for site in surface_sites {
        for ix in 0..MESH_REPEAT {
            for iy in 0..MESH_REPEAT {
                let fx = ix as f64 * matrix[0][0] + iy as f64 * matrix[1][0];
                let fy = ix as f64 * matrix[0][1] + iy as f64 * matrix[1][1];
                let fz = ix as f64 * matrix[0][2] + iy as f64 * matrix[1][2];
                mesh.push(MeshSite {
                    atom: site.atom,
                    cart: [site.cart[0] + fx, site.cart[1] + fy, site.cart[2] + fz],
                });
            }
        }
    }
    mesh
}

fn site_ensembles(mesh: &[MeshSite], triangles: &[[usize; 3]]) -> (Vec<Candidate>, Vec<Candidate>) {
    let mut bridges = Vec::new();
    let mut hollows = Vec::new();
    for triangle in triangles {
        let [first, second, third] = *triangle;
        let Some(&a) = mesh.get(first) else {
            continue;
        };
        let (Some(&b), Some(&c)) = (mesh.get(second), mesh.get(third)) else {
            continue;
        };
        for (left, right) in [(second, third), (first, third), (first, second)] {
            if let (Some(lhs), Some(rhs)) = (mesh.get(left), mesh.get(right)) {
                let base = [
                    (lhs.cart[0] + rhs.cart[0]) / 2.0,
                    (lhs.cart[1] + rhs.cart[1]) / 2.0,
                    (lhs.cart[2] + rhs.cart[2]) / 2.0,
                ];
                bridges.push(Candidate {
                    base,
                    atoms: atom_set(&[lhs.atom, rhs.atom]),
                });
            }
        }
        let obtuse = [
            (first, second, third),
            (second, first, third),
            (third, first, second),
        ]
        .iter()
        .any(|(corner_index, left_index, right_index)| {
            let (Some(corner), Some(left), Some(right)) = (
                mesh.get(*corner_index),
                mesh.get(*left_index),
                mesh.get(*right_index),
            ) else {
                return false;
            };
            let left_vec = subtract(left.cart, corner.cart);
            let right_vec = subtract(right.cart, corner.cart);
            let denominator = norm(left_vec) * norm(right_vec);
            denominator > 0.0 && dot(left_vec, right_vec) / denominator < OBTUSE_COSINE
        });
        if !obtuse {
            let base = [
                (a.cart[0] + b.cart[0] + c.cart[0]) / 3.0,
                (a.cart[1] + b.cart[1] + c.cart[1]) / 3.0,
                (a.cart[2] + b.cart[2] + c.cart[2]) / 3.0,
            ];
            hollows.push(Candidate {
                base,
                atoms: atom_set(&[a.atom, b.atom, c.atom]),
            });
        }
    }
    (bridges, hollows)
}

#[allow(clippy::too_many_arguments)] // one pipeline stage per pymatgen step
fn append_kind(
    result: &mut Vec<AdsorptionSite>,
    kind: AdsorptionKind,
    candidates: Vec<Candidate>,
    interior_filter: bool,
    lattice: &Lattice,
    ops: &[SymOp],
    tolerance: f64,
    mvec: [f64; 3],
) {
    let filtered = if interior_filter {
        candidates
            .into_iter()
            .filter(|candidate| {
                let frac = lattice.to_frac(candidate.base);
                frac[0] > 1.0 && frac[0] < 4.0 && frac[1] > 1.0 && frac[1] < 4.0
            })
            .collect()
    } else {
        candidates
    };
    let reduced = near_reduce(filtered, lattice, tolerance);
    let wrapped = put_inside(reduced, lattice);
    let unique = symmetry_reduce(wrapped, lattice, ops, tolerance);
    for candidate in unique {
        let position = add(candidate.base, scale(mvec, ADSORBATE_DISTANCE));
        result.push(AdsorptionSite {
            kind,
            position,
            frac: lattice.to_frac(position),
            atoms: candidate.atoms,
        });
    }
}

fn near_reduce(candidates: Vec<Candidate>, lattice: &Lattice, tolerance: f64) -> Vec<Candidate> {
    let mut kept = Vec::new();
    let mut unique_fracs: Vec<[f64; 3]> = Vec::new();
    for mut candidate in candidates {
        let frac = lattice.to_frac(candidate.base);
        if unique_fracs
            .iter()
            .any(|existing| frac_close(*existing, frac, tolerance))
        {
            continue;
        }
        unique_fracs.push(frac);
        candidate.base = lattice.to_cart(frac);
        kept.push(candidate);
    }
    kept
}

fn put_inside(candidates: Vec<Candidate>, lattice: &Lattice) -> Vec<Candidate> {
    candidates
        .into_iter()
        .map(|mut candidate| {
            let frac = lattice
                .to_frac(candidate.base)
                .map(|value| value - value.floor());
            candidate.base = lattice.to_cart(frac);
            candidate
        })
        .collect()
}

fn symmetry_reduce(
    candidates: Vec<Candidate>,
    lattice: &Lattice,
    ops: &[SymOp],
    tolerance: f64,
) -> Vec<Candidate> {
    let mut kept = Vec::new();
    let mut unique_fracs: Vec<[f64; 3]> = Vec::new();
    for mut candidate in candidates {
        let frac = lattice.to_frac(candidate.base);
        let images: Vec<[f64; 3]> = ops.iter().map(|operation| operation.apply(frac)).collect();
        let duplicate = unique_fracs.iter().any(|existing| {
            images
                .iter()
                .any(|image| frac_close(*existing, *image, tolerance))
        });
        if duplicate {
            continue;
        }
        unique_fracs.push(frac);
        candidate.base = lattice.to_cart(frac);
        kept.push(candidate);
    }
    kept
}

fn frac_close(first: [f64; 3], second: [f64; 3], tolerance: f64) -> bool {
    first.iter().zip(second.iter()).all(|(left, right)| {
        let difference = left - right;
        (difference - difference.round()).abs() < tolerance
    })
}

fn atom_set(atoms: &[usize]) -> Vec<usize> {
    let mut values = atoms.to_vec();
    values.sort_unstable();
    values.dedup();
    values
}

fn scale(vector: [f64; 3], factor: f64) -> [f64; 3] {
    [vector[0] * factor, vector[1] * factor, vector[2] * factor]
}
