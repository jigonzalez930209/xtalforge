//! Space-group browser report with Wyckoff and reflection tables (Task 24.3.8).

use serde::Serialize;
use xtalforge_core::Error;
use xtalforge_symmetry::{SpaceGroup, WyckoffPosition};

use crate::extinction::is_systematically_absent;

/// One Wyckoff position in the report.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct WyckoffReport {
    /// Wyckoff letter.
    pub letter: String,
    /// Conventional multiplicity.
    pub multiplicity: usize,
    /// Oriented site-symmetry symbol.
    pub site_symmetry: String,
    /// Coordinate triplet template.
    pub coordinates: String,
}

/// Systematic absences on the fixed probe grid.
#[derive(Debug, Clone, PartialEq, Eq, Serialize)]
pub struct ReflectionConditions {
    /// Human-readable probe definition.
    pub probe: String,
    /// Reflections that are systematically absent.
    pub absent: Vec<[i32; 3]>,
}

/// Browsable space-group description.
#[derive(Debug, Clone, PartialEq, Serialize)]
pub struct SpaceGroupReport {
    /// ITA number.
    pub number: u32,
    /// Hall number.
    pub hall_number: u32,
    /// Short Hermann-Mauguin symbol.
    pub hm_short: String,
    /// Full Hermann-Mauguin symbol.
    pub hm_full: String,
    /// Hall symbol.
    pub hall_symbol: String,
    /// Setting description.
    pub setting: String,
    /// Centering letter.
    pub centering: char,
    /// Crystal system.
    pub crystal_system: String,
    /// Lattice system.
    pub lattice_system: String,
    /// Point group.
    pub point_group: String,
    /// Schoenflies symbol.
    pub schoenflies: String,
    /// Bravais class.
    pub bravais: String,
    /// Laue class.
    pub laue_class: String,
    /// Whether inversion is present.
    pub centrosymmetric: bool,
    /// Whether the group is chiral.
    pub chiral: bool,
    /// Symmetry operations as triplets.
    pub operations: Vec<String>,
    /// Wyckoff positions.
    pub wyckoffs: Vec<WyckoffReport>,
    /// Systematic absences on the probe grid.
    pub reflection_conditions: ReflectionConditions,
}

/// Builds the browser report for an ITA number, H-M symbol or Hall symbol.
///
/// # Errors
///
/// Returns the parse error or the errors of the Wyckoff/absence lookup.
pub fn spacegroup_report(symbol: &str) -> Result<SpaceGroupReport, Error> {
    let group = SpaceGroup::parse(symbol)?;
    let wyckoffs = WyckoffPosition::list(group.hall_number)?
        .into_iter()
        .map(|position| WyckoffReport {
            letter: position.letter.to_string(),
            multiplicity: position.multiplicity,
            site_symmetry: position.site_symmetry,
            coordinates: position.coordinates,
        })
        .collect();
    let mut absent = Vec::new();
    for h in -2..=2 {
        for k in -2..=2 {
            for l in -2..=2 {
                if (h, k, l) == (0, 0, 0) {
                    continue;
                }
                if is_systematically_absent(&group.operations, [h, k, l])? {
                    absent.push([h, k, l]);
                }
            }
        }
    }
    let centrosymmetric = group.is_centrosymmetric();
    let chiral = group.is_chiral();
    Ok(SpaceGroupReport {
        number: group.number,
        hall_number: group.hall_number,
        hm_short: group.hm_short,
        hm_full: group.hm_full,
        hall_symbol: group.hall_symbol,
        setting: group.setting,
        centering: group.centering,
        crystal_system: group.crystal_system.to_owned(),
        lattice_system: group.lattice_system.to_owned(),
        point_group: group.point_group,
        schoenflies: group.schoenflies,
        bravais: group.bravais,
        laue_class: group.laue_class,
        centrosymmetric,
        chiral,
        operations: group
            .operations
            .iter()
            .map(xtalforge_core::SymOp::triplet)
            .collect(),
        wyckoffs,
        reflection_conditions: ReflectionConditions {
            probe: "h,k,l in -2..=2 excluding 0,0,0".to_owned(),
            absent,
        },
    })
}
