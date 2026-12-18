//! Slab symmetry operations for adsorption-site reduction.

use std::collections::BTreeMap;

use moyo::MoyoDataset;
use moyo::base::{AngleTolerance, Cell, Lattice as MoyoLattice, Position};
use moyo::data::Setting;

use crate::{Error, Structure, SymOp};

/// Returns the space-group operations of a slab in its own cell.
///
/// This uses the same tolerance and operation convention as pymatgen's
/// `SpacegroupAnalyzer(slab, 0.1)` so the symmetry reduction of adsorption
/// sites is reproducible.
pub(crate) fn operations(slab: &Structure, symprec: f64) -> Result<Vec<SymOp>, Error> {
    let p1 = slab.p1()?;
    if p1.atoms.is_empty() {
        return Err(Error::InvalidInput(
            "a symmetry search needs at least one atom".to_owned(),
        ));
    }
    let lattice = MoyoLattice::from_basis(p1.lattice.matrix());
    let mut types: BTreeMap<(String, i64), i32> = BTreeMap::new();
    let mut numbers = Vec::with_capacity(p1.atoms.len());
    let mut positions = Vec::with_capacity(p1.atoms.len());
    for atom in &p1.atoms {
        if !atom.frac.iter().all(|value| value.is_finite()) {
            return Err(Error::InvalidInput(
                "an atom has non-finite coordinates".to_owned(),
            ));
        }
        let occupancy = (atom.occupancy * 1000.0).round() as i64;
        let next = types.len() as i32 + 1;
        let number = *types
            .entry((atom.element.clone(), occupancy))
            .or_insert(next);
        numbers.push(number);
        positions.push(Position::new(atom.frac[0], atom.frac[1], atom.frac[2]));
    }
    let cell = Cell::new(lattice, positions, numbers);
    let dataset = MoyoDataset::new(
        &cell,
        symprec,
        AngleTolerance::Default,
        Setting::Spglib,
        false,
    )
    .map_err(|error| {
        Error::Symmetry(format!(
            "moyo slab search failed at symprec={symprec} A: {error}"
        ))
    })?;
    dataset
        .operations
        .iter()
        .map(|operation| {
            SymOp::new(
                operation.rotation_as_array(),
                operation.translation_as_array(),
            )
            .map_err(|error| {
                Error::Symmetry(format!("moyo returned an invalid operation: {error}"))
            })
        })
        .collect()
}
