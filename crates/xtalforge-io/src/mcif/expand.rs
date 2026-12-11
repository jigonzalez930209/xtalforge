//! Magnetic asymmetric-unit expansion for magCIF (Task 23.2.11).

use xtalforge_core::{Error, MagneticAxis, MagneticMoment, Structure, StructureBuilder};

use super::{MAGNETIC_OPERATIONS_KEY, MagneticSymOp, read_mcif};

/// Expands a magCIF asymmetric unit under its magnetic operations.
///
/// Positions are expanded by the spatial part of every magnetic operation and
/// moments are transformed as axial vectors (a determinant sign and the
/// rotation), with an extra sign for time reversal. The result is a P1
/// structure with one site per magnetic atom and explicit moments; the
/// magnetic operations are consumed and not stored in the P1 result.
///
/// Use [`read_mcif_expanded`] to read and expand in one step.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] when the magnetic operation metadata is
/// malformed, and [`Error::Symmetry`] when two images of the same element meet
/// at the same position with different moments.
pub fn expand_magnetic_asymmetric_unit(structure: &Structure) -> Result<Structure, Error> {
    let operations = match structure.metadata().get(MAGNETIC_OPERATIONS_KEY) {
        Some(value) => {
            serde_json::from_value::<Vec<MagneticSymOp>>(value.clone()).map_err(|error| {
                Error::InvalidInput(format!("could not read the magnetic operations: {error}"))
            })?
        }
        None => Vec::new(),
    };
    if operations.is_empty() {
        return structure.p1().and_then(|p1| {
            let mut builder =
                StructureBuilder::new(structure.name(), *structure.lattice()).hall("P 1");
            for (key, value) in structure.metadata() {
                if key == MAGNETIC_OPERATIONS_KEY {
                    continue;
                }
                builder = builder.metadata(key.clone(), value.clone());
            }
            for atom in &p1.atoms {
                let Some(site) = structure.sites().get(atom.site_idx) else {
                    continue;
                };
                builder = builder.site(site.clone().with_frac(atom.frac)?);
            }
            builder.build()
        });
    }
    let tolerance = 1e-4_f64;
    let mut expanded: Vec<(String, [f64; 3], [f64; 3])> = Vec::new();
    let mut sites = Vec::new();
    for site in structure.sites() {
        let original = moment_vector(site.magnetic_moment().as_ref());
        for operation in &operations {
            let image = operation.operation.apply(site.frac());
            let image = [
                image[0].rem_euclid(1.0),
                image[1].rem_euclid(1.0),
                image[2].rem_euclid(1.0),
            ];
            let moment = transform_moment(
                original,
                operation.operation.rotation(),
                operation.time_reversal,
            )?;
            let mut duplicate = false;
            for (element, position, existing) in &expanded {
                if element != site.element() {
                    continue;
                }
                if structure.lattice().distance(*position, image) > tolerance {
                    continue;
                }
                if existing
                    .iter()
                    .zip(moment.iter())
                    .any(|(first, second)| (first - second).abs() > tolerance)
                {
                    return Err(Error::Symmetry(format!(
                        "magnetic images of {} at [{:.6}, {:.6}, {:.6}] carry different moments",
                        site.label(),
                        image[0],
                        image[1],
                        image[2]
                    )));
                }
                duplicate = true;
                break;
            }
            if duplicate {
                continue;
            }
            expanded.push((site.element().to_owned(), image, moment));
            sites.push(
                site.clone()
                    .with_frac(image)?
                    .with_magnetic_moment(MagneticMoment::vector(moment)?),
            );
        }
    }
    let mut builder = StructureBuilder::new(structure.name(), *structure.lattice()).hall("P 1");
    for (key, value) in structure.metadata() {
        if key == MAGNETIC_OPERATIONS_KEY {
            continue;
        }
        builder = builder.metadata(key.clone(), value.clone());
    }
    for site in sites {
        builder = builder.site(site);
    }
    builder.build()
}

/// Reads a magCIF document and expands its magnetic asymmetric unit.
///
/// # Errors
///
/// Returns the errors of [`read_mcif`] or
/// [`expand_magnetic_asymmetric_unit`].
pub fn read_mcif_expanded(text: &str) -> Result<Structure, Error> {
    let structure = read_mcif(text)?;
    expand_magnetic_asymmetric_unit(&structure)
}

fn moment_vector(moment: Option<&MagneticMoment>) -> [f64; 3] {
    match moment {
        Some(MagneticMoment::Collinear { axis, magnitude }) => match axis {
            MagneticAxis::A => [*magnitude, 0.0, 0.0],
            MagneticAxis::B => [0.0, *magnitude, 0.0],
            MagneticAxis::C => [0.0, 0.0, *magnitude],
        },
        Some(MagneticMoment::NonCollinear { components }) => *components,
        None => [0.0, 0.0, 0.0],
    }
}

fn transform_moment(
    moment: [f64; 3],
    rotation: [[i32; 3]; 3],
    time_reversal: bool,
) -> Result<[f64; 3], Error> {
    let [[a, b, c], [d, e, f], [g, h, i]] = rotation;
    let determinant = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
    if determinant != 1 && determinant != -1 {
        return Err(Error::Symmetry(format!(
            "magnetic operation has a non-unimodular rotation (det={determinant})"
        )));
    }
    let sign = if time_reversal { -1.0 } else { 1.0 } * f64::from(determinant);
    Ok([
        sign * (f64::from(a) * moment[0] + f64::from(b) * moment[1] + f64::from(c) * moment[2]),
        sign * (f64::from(d) * moment[0] + f64::from(e) * moment[1] + f64::from(f) * moment[2]),
        sign * (f64::from(g) * moment[0] + f64::from(h) * moment[1] + f64::from(i) * moment[2]),
    ])
}
