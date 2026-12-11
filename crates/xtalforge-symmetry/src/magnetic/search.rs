//! Internal magnetic search and moment reading (Task 24.3.5).

use nalgebra::Vector3;
use serde_json::Value;
use xtalforge_core::{Error, MagneticMoment, P1Cell, Structure};

use moyo::MoyoMagneticDataset;
use moyo::base::{
    AngleTolerance, Collinear, MagneticCell, NonCollinear, RotationMagneticMomentAction,
};

use super::{MagneticDataset, MagneticOperation, MagneticSymmetryOptions, validate_options};
use crate::convert::to_moyo;

pub(super) enum MomentSet {
    Collinear(Vec<f64>),
    NonCollinear(Vec<[f64; 3]>),
}

pub(super) fn run_search(
    p1: &P1Cell,
    moments: &MomentSet,
    options: &MagneticSymmetryOptions,
) -> Result<MagneticDataset, Error> {
    validate_options(options)?;
    let expected = match moments {
        MomentSet::Collinear(values) => values.len(),
        MomentSet::NonCollinear(values) => values.len(),
    };
    if expected != p1.atoms.len() {
        return Err(Error::InvalidInput(format!(
            "expected {} magnetic moments, got {expected}",
            p1.atoms.len()
        )));
    }
    let moyo_cell = to_moyo(p1)?;
    match moments {
        MomentSet::Collinear(values) => {
            let magnetic_moments = values.iter().copied().map(Collinear).collect();
            let magnetic_cell = MagneticCell::from_cell(moyo_cell.cell, magnetic_moments);
            let dataset = MoyoMagneticDataset::new(
                &magnetic_cell,
                options.symprec,
                AngleTolerance::Default,
                options.mag_symprec,
                RotationMagneticMomentAction::Axial,
                options.rotate_basis,
            )
            .map_err(|error| {
                Error::Symmetry(format!(
                    "magnetic search failed at symprec={} A: {error}",
                    options.symprec
                ))
            })?;
            dataset_to_result(dataset)
        }
        MomentSet::NonCollinear(values) => {
            let magnetic_moments = values
                .iter()
                .map(|value| NonCollinear(Vector3::new(value[0], value[1], value[2])))
                .collect();
            let magnetic_cell = MagneticCell::from_cell(moyo_cell.cell, magnetic_moments);
            let dataset = MoyoMagneticDataset::new(
                &magnetic_cell,
                options.symprec,
                AngleTolerance::Default,
                options.mag_symprec,
                RotationMagneticMomentAction::Axial,
                options.rotate_basis,
            )
            .map_err(|error| {
                Error::Symmetry(format!(
                    "magnetic search failed at symprec={} A: {error}",
                    options.symprec
                ))
            })?;
            dataset_to_result(dataset)
        }
    }
}

fn dataset_to_result<M: moyo::base::MagneticMoment>(
    dataset: MoyoMagneticDataset<M>,
) -> Result<MagneticDataset, Error> {
    let operations = dataset
        .magnetic_operations
        .iter()
        .map(|operation| MagneticOperation {
            rotation: operation.operation.rotation_as_array(),
            translation: operation.operation.translation_as_array(),
            time_reversal: operation.time_reversal,
        })
        .collect();
    let bns_number = moyo::data::get_magnetic_space_group_type(dataset.uni_number)
        .map_or_else(String::new, |kind| kind.bns_number.to_owned());
    Ok(MagneticDataset {
        uni_number: dataset.uni_number as u32,
        bns_number,
        operations,
        orbits: dataset.orbits,
    })
}

pub(super) fn read_moments(
    structure: &Structure,
    p1: &P1Cell,
    strict: bool,
) -> Result<MomentSet, Error> {
    let [a, b, c] = p1.lattice.matrix();
    let [length_a, length_b, length_c] = p1.lattice.lengths();
    let unit = |vector: [f64; 3], length: f64| {
        [vector[0] / length, vector[1] / length, vector[2] / length]
    };
    let unit_a = unit(a, length_a);
    let unit_b = unit(b, length_b);
    let unit_c = unit(c, length_c);
    let crystal_to_cartesian = |moment: [f64; 3]| {
        [
            moment[0] * unit_a[0] + moment[1] * unit_b[0] + moment[2] * unit_c[0],
            moment[0] * unit_a[1] + moment[1] * unit_b[1] + moment[2] * unit_c[1],
            moment[0] * unit_a[2] + moment[1] * unit_b[2] + moment[2] * unit_c[2],
        ]
    };
    let mut vectors = Vec::with_capacity(p1.atoms.len());
    for atom in &p1.atoms {
        let site = structure.sites().get(atom.site_idx);
        let vector = match site.and_then(|site| site.magnetic_moment()) {
            Some(MagneticMoment::Collinear { axis, magnitude }) => {
                crystal_to_cartesian(magnetic_axis_components(axis, magnitude))
            }
            Some(MagneticMoment::NonCollinear { components }) => crystal_to_cartesian(components),
            None => match site.and_then(|site| site.props().get("magmom")) {
                None | Some(Value::Null) => [0.0, 0.0, 0.0],
                Some(Value::Number(number)) => {
                    let value = number.as_f64().ok_or_else(|| {
                        Error::InvalidInput(
                            "a magnetic moment is not representable as f64".to_owned(),
                        )
                    })?;
                    // A numeric magmom is a scalar along Cartesian z.
                    [0.0, 0.0, value]
                }
                Some(_) if strict => {
                    return Err(Error::InvalidInput(format!(
                        "atom {} carries a non-numeric magmom",
                        atom.label
                    )));
                }
                Some(_) => [0.0, 0.0, 0.0],
            },
        };
        if !vector.iter().all(|value| value.is_finite()) {
            return Err(Error::InvalidInput(
                "magnetic moments must be finite".to_owned(),
            ));
        }
        vectors.push(vector);
    }
    // moyo's Collinear scalar is along Cartesian z. Use it only when every
    // moment lies on that axis; other common axes need the vector action.
    if vectors
        .iter()
        .all(|vector| vector[0] == 0.0 && vector[1] == 0.0)
    {
        Ok(MomentSet::Collinear(
            vectors.iter().map(|vector| vector[2]).collect(),
        ))
    } else {
        Ok(MomentSet::NonCollinear(vectors))
    }
}

fn magnetic_axis_components(axis: xtalforge_core::MagneticAxis, magnitude: f64) -> [f64; 3] {
    match axis {
        xtalforge_core::MagneticAxis::A => [magnitude, 0.0, 0.0],
        xtalforge_core::MagneticAxis::B => [0.0, magnitude, 0.0],
        xtalforge_core::MagneticAxis::C => [0.0, 0.0, magnitude],
    }
}
