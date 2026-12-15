//! Layer-by-layer covalent adsorption sites (Task 17.3.2).
//!
//! This path is used when [`TerminationOptions::site_layers`] requests more
//! than the top layer. The single-layer default uses the Delaunay network in
//! [`super::adsorption_pymatgen`].

use super::sites::{AdsorptionKind, AdsorptionSite};
use crate::{Error, Structure, TerminationOptions};

/// Enumerates top, bridge and hollow sites of the requested slab layers.
pub(crate) fn find_layers(
    slab: &Structure,
    tolerance: f64,
    options: &TerminationOptions,
) -> Result<Vec<AdsorptionSite>, Error> {
    let p1 = slab.p1()?;
    let mut sites: Vec<AdsorptionSite> = Vec::new();
    let mut remaining: Vec<usize> = (0..p1.atoms.len()).collect();
    for _ in 0..options.site_layers {
        let Some(top) = remaining
            .iter()
            .filter_map(|index| p1.atoms.get(*index))
            .map(|atom| atom.frac[2])
            .reduce(f64::max)
        else {
            break;
        };
        let mut surface: Vec<usize> = Vec::new();
        let mut rest: Vec<usize> = Vec::new();
        for index in remaining {
            let inside = p1
                .atoms
                .get(index)
                .is_some_and(|atom| (atom.frac[2] - top).abs() <= tolerance);
            if inside {
                surface.push(index);
            } else {
                rest.push(index);
            }
        }
        layer_sites(&p1, top, &surface, &mut sites)?;
        remaining = rest;
    }
    deduplicate(&mut sites, tolerance);
    Ok(sites)
}

/// Adds the top, bridge and hollow sites of one atomic layer.
fn layer_sites(
    p1: &crate::P1Cell,
    top: f64,
    surface: &[usize],
    sites: &mut Vec<AdsorptionSite>,
) -> Result<(), Error> {
    for &index in surface {
        let Some(atom) = p1.atoms.get(index) else {
            continue;
        };
        let frac = [atom.frac[0], atom.frac[1], top];
        sites.push(AdsorptionSite {
            kind: AdsorptionKind::Top,
            position: p1.lattice.to_cart(frac),
            frac,
            atoms: vec![index],
        });
    }
    let mut bonds = Vec::new();
    for (position, &first) in surface.iter().enumerate() {
        for &second in surface.iter().skip(position + 1) {
            let (Some(a), Some(b)) = (p1.atoms.get(first), p1.atoms.get(second)) else {
                continue;
            };
            let distance = p1.lattice.distance(a.frac, b.frac);
            let radius = crate::elements::element_by_symbol(&a.element)?.covalent_radius
                + crate::elements::element_by_symbol(&b.element)?.covalent_radius;
            if distance <= 1.25 * radius {
                bonds.push((first, second));
                let frac = [
                    (a.frac[0] + b.frac[0]) / 2.0,
                    (a.frac[1] + b.frac[1]) / 2.0,
                    top,
                ];
                sites.push(AdsorptionSite {
                    kind: AdsorptionKind::Bridge,
                    position: p1.lattice.to_cart(frac),
                    frac,
                    atoms: vec![first, second],
                });
            }
        }
    }
    for (position, &first) in surface.iter().enumerate() {
        for (other, &second) in surface.iter().enumerate().skip(position + 1) {
            for &third in surface.iter().skip(other + 1) {
                let has = |a: usize, b: usize| {
                    bonds.iter().any(|entry| {
                        (entry.0 == a && entry.1 == b) || (entry.0 == b && entry.1 == a)
                    })
                };
                if !(has(first, second) && has(second, third) && has(first, third)) {
                    continue;
                }
                let (Some(a), Some(b), Some(c)) = (
                    p1.atoms.get(first),
                    p1.atoms.get(second),
                    p1.atoms.get(third),
                ) else {
                    continue;
                };
                let frac = [
                    (a.frac[0] + b.frac[0] + c.frac[0]) / 3.0,
                    (a.frac[1] + b.frac[1] + c.frac[1]) / 3.0,
                    top,
                ];
                sites.push(AdsorptionSite {
                    kind: AdsorptionKind::Hollow,
                    position: p1.lattice.to_cart(frac),
                    frac,
                    atoms: vec![first, second, third],
                });
            }
        }
    }
    Ok(())
}

fn deduplicate(sites: &mut Vec<AdsorptionSite>, tolerance: f64) {
    let mut kept: Vec<AdsorptionSite> = Vec::new();
    for site in sites.drain(..) {
        let duplicate = kept.iter().any(|existing| {
            existing.kind == site.kind
                && existing.atoms.iter().all(|atom| site.atoms.contains(atom))
                && distance(existing.position, site.position) <= tolerance
        });
        if !duplicate {
            kept.push(site);
        }
    }
    kept.sort_by(|first, second| {
        kind_order(first.kind)
            .cmp(&kind_order(second.kind))
            .then_with(|| {
                first
                    .position
                    .partial_cmp(&second.position)
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    });
    *sites = kept;
}

fn kind_order(kind: AdsorptionKind) -> u8 {
    match kind {
        AdsorptionKind::Top => 0,
        AdsorptionKind::Bridge => 1,
        AdsorptionKind::Hollow => 2,
    }
}

fn distance(first: [f64; 3], second: [f64; 3]) -> f64 {
    let dx = first[0] - second[0];
    let dy = first[1] - second[1];
    let dz = first[2] - second[2];
    (dx * dx + dy * dy + dz * dz).sqrt()
}
