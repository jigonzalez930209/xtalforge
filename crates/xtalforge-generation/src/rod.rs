//! Rod groups and their generator (Task 20.1.3).
//!
//! The complete table of 75 rod groups is stored in
//! `data/rod_groups.json`, derived from the PyXtal 1.1.5 rod-group tables
//! (MIT). Each entry holds the full operation set and the affine map from the
//! free parameters to one representative of every Wyckoff position, so the
//! generator chooses Wyckoff multiplicities exactly like the crystal and layer
//! generators.

#![allow(clippy::indexing_slicing)] // fixed three-component vectors and bounded orbit arrays

use serde::{Deserialize, Serialize};
use serde_json::json;
use xtalforge_core::{Error, Lattice, Site, StructureBuilder, SymOp};

use crate::geometry::{minimum_distance, operations_preserve, orbit, wrap};
use crate::lowdim::{LowDimCrystal, validate_common};
use crate::rng::SplitMix64;
use crate::wyckoff::choose_orbit_letters;

const ROD_GROUPS_JSON: &str = include_str!("../data/rod_groups.json");

/// One rod group.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct RodGroup {
    /// Catalogue number (1 to 75).
    pub number: u32,
    /// Hermann-Mauguin symbol used by this catalogue.
    pub symbol: String,
    /// Operations of the group about the chain axis.
    pub operations: Vec<SymOp>,
}

/// The complete 75-rod-group table.
///
/// # Errors
///
/// Returns [`Error::DataJson`] when an operation cannot be built from the
/// embedded catalogue.
pub fn rod_groups() -> Result<Vec<RodGroup>, Error> {
    let catalog = catalog()?;
    let mut groups = Vec::with_capacity(catalog.groups.len());
    for group in &catalog.groups {
        let operations = operations(group)?;
        groups.push(RodGroup {
            number: group.number,
            symbol: group.symbol.clone(),
            operations,
        });
    }
    Ok(groups)
}

/// Options for [`generate_rod_crystal`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RodCrystalOptions {
    /// Rod-group number in the [`rod_groups`] catalogue (`1` to `75`).
    pub rod_group: u32,
    /// Element symbols and counts per repeat unit.
    pub composition: Vec<(String, u32)>,
    /// Repeat length along the chain in Angstrom.
    pub repeat: f64,
    /// Smallest allowed periodic distance in Angstrom.
    pub min_distance: f64,
    /// Number of attempts before the generator reports failure.
    pub max_attempts: usize,
    /// Explicit seed.
    pub seed: u64,
}

impl RodCrystalOptions {
    /// Options with a 5 A repeat and a 1.0 A minimum distance.
    #[must_use]
    pub fn new(rod_group: u32, composition: Vec<(String, u32)>, seed: u64) -> Self {
        Self {
            rod_group,
            composition,
            repeat: 5.0,
            min_distance: 1.0,
            max_attempts: 64,
            seed,
        }
    }
}

/// Generates one random rod crystal.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for invalid options or exhausted attempts,
/// and propagates catalogue and structure-construction errors.
pub fn generate_rod_crystal(options: &RodCrystalOptions) -> Result<LowDimCrystal, Error> {
    if !options.repeat.is_finite() || options.repeat <= 0.0 {
        return Err(Error::InvalidInput(
            "the rod repeat must be positive and finite".to_owned(),
        ));
    }
    validate_common(
        &options.composition,
        options.min_distance,
        options.max_attempts,
    )?;
    let catalog = catalog()?;
    let group = catalog
        .groups
        .iter()
        .find(|group| group.number == options.rod_group)
        .ok_or_else(|| {
            Error::InvalidInput(format!(
                "rod-group number must be in 1..={}, got {}",
                catalog.groups.len(),
                options.rod_group
            ))
        })?;
    let group_operations = operations(group)?;
    let positions: Vec<(usize, char, bool)> = group
        .wyckoffs
        .iter()
        .map(|position| {
            let flexible = position
                .matrix
                .iter()
                .flatten()
                .any(|coefficient| *coefficient != 0);
            (position.multiplicity, position.letter, flexible)
        })
        .collect();
    let mut rng = SplitMix64::new(options.seed);
    let mut last_reason = String::from("no candidate was tried");
    for attempt in 1..=options.max_attempts {
        let Some(selection) = choose_orbit_letters(&options.composition, &positions, &mut rng)
        else {
            last_reason = "the composition cannot be expressed with the rod Wyckoff \
                multiplicities"
                .to_owned();
            continue;
        };
        let lattice = rod_lattice(&group.lattice_type, options.repeat)?;
        let mut builder = StructureBuilder::new(format!("rod-{}", group.symbol), lattice)
            .hall("P 1")
            .metadata("generator", json!("rod"))
            .metadata("rod_group", json!(group.number))
            .metadata("seed", json!(options.seed));
        for operation in &group_operations {
            builder = builder.operation(*operation);
        }
        let mut letters = Vec::with_capacity(selection.len());
        let mut collapsed = false;
        for (index, chosen) in selection.iter().enumerate() {
            let Some(position) = group.wyckoffs.get(chosen.position) else {
                collapsed = true;
                break;
            };
            let free = [rng.uniform(), rng.uniform(), rng.uniform()];
            let point = affine_point(position, free);
            let images = orbit(&[point], &group_operations, &lattice);
            if images.len() != position.multiplicity {
                collapsed = true;
                break;
            }
            let site = Site::new(
                format!("{}{}", chosen.element, index + 1),
                &chosen.element,
                point,
            )?;
            builder = builder.site(site);
            letters.push(position.letter.to_string());
        }
        if collapsed {
            last_reason =
                "a candidate collapsed its Wyckoff orbit or violated the minimum distance"
                    .to_owned();
            continue;
        }
        let structure = builder.build()?;
        if minimum_distance(&structure)? < options.min_distance {
            last_reason = "a candidate violated the minimum distance".to_owned();
            continue;
        }
        if operations_preserve(&structure, &group_operations)? {
            return Ok(LowDimCrystal {
                structure,
                layer_group: group.number,
                hm_symbol: group.symbol.clone(),
                wyckoffs: letters,
                attempt,
                seed: options.seed,
            });
        }
    }
    Err(Error::InvalidInput(format!(
        "could not generate rod group {} after {} attempts: {last_reason}",
        options.rod_group, options.max_attempts
    )))
}

fn rod_lattice(lattice_type: &str, repeat: f64) -> Result<Lattice, Error> {
    let gamma = if lattice_type == "hexagonal" {
        120.0
    } else {
        90.0
    };
    Lattice::from_parameters(20.0, 20.0, repeat, 90.0, 90.0, gamma)
}

fn affine_point(position: &RodWyckoff, free: [f64; 3]) -> [f64; 3] {
    let mut point = [0.0; 3];
    for (axis, row) in position.matrix.iter().enumerate() {
        point[axis] = f64::from(row[0]) * free[0]
            + f64::from(row[1]) * free[1]
            + f64::from(row[2]) * free[2]
            + position.translation[axis];
    }
    wrap(point)
}

fn catalog() -> Result<RodCatalog, Error> {
    serde_json::from_str(ROD_GROUPS_JSON).map_err(|error| Error::DataJson {
        name: "rod_groups.json".to_owned(),
        reason: error.to_string(),
    })
}

fn operations(group: &RodData) -> Result<Vec<SymOp>, Error> {
    group
        .operations
        .iter()
        .map(|operation| SymOp::new(operation.rotation, operation.translation))
        .collect()
}

#[derive(Debug, Deserialize)]
struct RodCatalog {
    groups: Vec<RodData>,
}

#[derive(Debug, Deserialize)]
struct RodData {
    number: u32,
    symbol: String,
    lattice_type: String,
    operations: Vec<RodOperation>,
    wyckoffs: Vec<RodWyckoff>,
}

#[derive(Debug, Deserialize)]
struct RodOperation {
    rotation: [[i32; 3]; 3],
    translation: [f64; 3],
}

#[derive(Debug, Deserialize)]
struct RodWyckoff {
    multiplicity: usize,
    letter: char,
    matrix: [[i32; 3]; 3],
    translation: [f64; 3],
}
