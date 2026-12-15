//! Adsorption sites on a slab (Tasks 9.4.4 and 17.3.2).
//!
//! The default search covers the top surface layer with pymatgen's Delaunay
//! network. With [`TerminationOptions::site_layers`] it also enumerates the
//! layers below it.

use serde::{Deserialize, Serialize};

use crate::slab::TerminationOptions;
use crate::{Error, Site, Structure, StructureBuilder};

use super::adsorption_layers;
use super::adsorption_pymatgen;

/// Type of an adsorption site.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum AdsorptionKind {
    /// On top of one surface atom.
    Top,
    /// Above the midpoint of two bonded surface atoms.
    Bridge,
    /// Above the centroid of three or four bonded surface atoms.
    Hollow,
}

/// One adsorption site on a slab.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdsorptionSite {
    /// Site type.
    pub kind: AdsorptionKind,
    /// Cartesian position on the surface.
    pub position: [f64; 3],
    /// Fractional coordinates in the slab cell.
    pub frac: [f64; 3],
    /// P1 indices of the surface atoms that define the site.
    pub atoms: Vec<usize>,
}

/// Enumerates top, bridge and hollow sites of the uppermost slab layer.
///
/// The search follows pymatgen's `AdsorbateSiteFinder`: surface atoms within
/// `0.9` Angstrom of the top plane are connected through a 2D Delaunay
/// triangulation of a 5x5 surface mesh; bridge and hollow sites are the edge
/// midpoints and acute-triangle centroids, reduced by periodic near-duplicate
/// and slab-symmetry filters. The returned positions are `2` Angstrom along
/// the surface normal above the surface.
///
/// `tolerance` is the fractional periodic duplicate threshold used by the
/// near-duplicate and symmetry reductions.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an empty slab or a non-positive
/// tolerance, or the errors of the P1 expansion and symmetry search.
pub fn adsorption_sites(slab: &Structure, tolerance: f64) -> Result<Vec<AdsorptionSite>, Error> {
    adsorption_sites_with_options(slab, tolerance, &TerminationOptions::default())
}

/// Enumerates adsorption sites down to the requested number of layers.
///
/// [`TerminationOptions::site_layers`] selects how many atomic layers below
/// the top are searched; the default of `1` reproduces [`adsorption_sites`]
/// with the Delaunay network. Additional layers use the covalent top, bridge
/// and hollow ensembles of each layer and keep the fractional `z` of that
/// layer.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an empty slab, a non-positive
/// tolerance or invalid options, or the errors of the P1 expansion, symmetry
/// search or slab builder.
pub fn adsorption_sites_with_options(
    slab: &Structure,
    tolerance: f64,
    options: &TerminationOptions,
) -> Result<Vec<AdsorptionSite>, Error> {
    if !tolerance.is_finite() || tolerance <= 0.0 {
        return Err(Error::InvalidInput(
            "adsorption tolerance must be positive and finite".to_owned(),
        ));
    }
    crate::slab::validate_termination_options(options)?;
    if slab.p1()?.atoms.is_empty() {
        return Err(Error::InvalidInput("the slab has no atoms".to_owned()));
    }
    if options.site_layers == 1 {
        adsorption_pymatgen::find(slab, tolerance)
    } else {
        adsorption_layers::find_layers(slab, tolerance, options)
    }
}

/// Places a molecule above an adsorption site.
///
/// The molecule centroid is moved to `site.position` plus `offset` Angstrom
/// along the slab normal (the `c` axis of a slab cell), and its atoms are
/// appended in fractional coordinates of the slab.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an empty molecule or a non-finite
/// offset, or a builder error.
pub fn place_molecule(
    slab: &Structure,
    molecule: &Structure,
    site: &AdsorptionSite,
    offset: f64,
) -> Result<Structure, Error> {
    if !offset.is_finite() {
        return Err(Error::InvalidInput(
            "the adsorption offset must be finite".to_owned(),
        ));
    }
    let molecule_p1 = molecule.p1()?;
    if molecule_p1.atoms.is_empty() {
        return Err(Error::InvalidInput("the molecule has no atoms".to_owned()));
    }
    let normal = slab.lattice().plane_normal([0.0, 0.0, 1.0])?;
    let target = [
        site.position[0] + normal[0] * offset,
        site.position[1] + normal[1] * offset,
        site.position[2] + normal[2] * offset,
    ];
    let mut centroid = [0.0; 3];
    for atom in &molecule_p1.atoms {
        let cart = molecule_p1.lattice.to_cart(atom.frac);
        centroid[0] += cart[0];
        centroid[1] += cart[1];
        centroid[2] += cart[2];
    }
    let count = molecule_p1.atoms.len() as f64;
    centroid = [
        centroid[0] / count,
        centroid[1] / count,
        centroid[2] / count,
    ];
    let mut builder = StructureBuilder::new(slab.name(), *slab.lattice()).hall(slab.hall());
    for operation in slab.operations() {
        builder = builder.operation(*operation);
    }
    for site in slab.sites() {
        builder = builder.site(site.clone());
    }
    for atom in &molecule_p1.atoms {
        let cart = molecule_p1.lattice.to_cart(atom.frac);
        let moved = [
            cart[0] - centroid[0] + target[0],
            cart[1] - centroid[1] + target[1],
            cart[2] - centroid[2] + target[2],
        ];
        let frac = slab.lattice().to_frac(moved);
        builder = builder.site(
            Site::new(atom.label.clone(), &atom.element, frac)?.with_occupancy(atom.occupancy)?,
        );
    }
    for (key, value) in slab.metadata() {
        builder = builder.metadata(key.clone(), value.clone());
    }
    builder.build()
}
