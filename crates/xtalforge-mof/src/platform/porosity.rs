//! Native pore descriptors: PLD, LCD, accessible surface and volume
//! (Tasks 10.3.1-10.3.3).

use serde::{Deserialize, Serialize};
use std::collections::BTreeMap;
use xtalforge_analysis::{
    MonteCarloPorosityOptions, PoreSizeBin, ZeoPoreGeometry, default_radii, distance_grid,
    monte_carlo_porosity, zeo_pore_geometry,
};
use xtalforge_core::{Error, Structure};

use super::porosity_grid::percolating_axes;
pub use super::porosity_grid::{accessible_surface_area, percolation_radius};

#[derive(Deserialize)]
struct ZeoRadiiFile {
    radii: BTreeMap<String, f64>,
}

static ZEO_RADII_JSON: &str = include_str!("../../data/zeo-radii.json");

/// Zeo++ 0.3 `radTable` radii for every element present in the structure.
///
/// # Errors
///
/// Returns [`Error::InvalidInput`] for an unreadable table or an element
/// without a Zeo radius.
pub fn zeo_radii(structure: &Structure) -> Result<BTreeMap<String, f64>, Error> {
    static TABLE: std::sync::OnceLock<Result<BTreeMap<String, f64>, String>> =
        std::sync::OnceLock::new();
    let table = TABLE.get_or_init(|| {
        serde_json::from_str::<ZeoRadiiFile>(ZEO_RADII_JSON)
            .map(|file| file.radii)
            .map_err(|error| format!("could not read the Zeo++ radii: {error}"))
    });
    let table = match table {
        Ok(table) => table,
        Err(message) => return Err(Error::InvalidInput(message.clone())),
    };
    let mut radii = BTreeMap::new();
    for site in structure.sites() {
        let element = site.element().to_owned();
        let radius = table.get(&element).copied().ok_or_else(|| {
            Error::InvalidInput(format!("no Zeo++ radius for element {element:?}"))
        })?;
        radii.insert(element, radius);
    }
    Ok(radii)
}

/// Options for [`pore_descriptors`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PoreOptions {
    /// Grid spacing in Angstrom.
    pub spacing: f64,
    /// Probe radius for accessible surface and volume.
    pub probe_radius: f64,
    /// Probe radius for the channel-dimension test.
    pub channel_probe: f64,
    /// Use the Zeo++ 0.3 `radTable` instead of the element vdW radii.
    pub zeo_radii: bool,
}

impl Default for PoreOptions {
    fn default() -> Self {
        Self {
            spacing: 0.5,
            probe_radius: 1.2,
            channel_probe: 1.2,
            zeo_radii: false,
        }
    }
}

/// Standard geometric descriptors of a porous framework.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PoreDescriptors {
    /// Pore-limiting diameter from the voxel percolation threshold.
    ///
    /// This is not Zeo++'s free-sphere diameter; `pld_voxel` is the explicit
    /// name and `pld` is kept for 1.x compatibility. From 2.0 the Zeo++
    /// free-sphere value [`PoreDescriptors::df`] becomes `pld`.
    pub pld: f64,
    /// Explicit name for the voxel percolation threshold in Angstrom.
    pub pld_voxel: f64,
    /// Largest cavity diameter in Angstrom (Zeo++ `-res` `D_i`).
    pub lcd: f64,
    /// Zeo++ `-res` largest included sphere diameter `D_i`, in Angstrom.
    pub di: f64,
    /// Zeo++ `-res` largest free sphere diameter `D_f`, in Angstrom.
    pub df: f64,
    /// Zeo++ `-res` included sphere diameter along a free path `D_if`, in
    /// Angstrom.
    pub dif: f64,
    /// Accessible surface area in m2/g.
    pub asa_m2_g: f64,
    /// Accessible surface area in m2/cm3.
    pub asa_m2_cm3: f64,
    /// Accessible volume in cubic Angstrom.
    pub accessible_volume: f64,
    /// Void fraction.
    pub void_fraction: f64,
    /// Zeo++ `-sa` Monte-Carlo accessible surface area in m2/g (1000
    /// directions per atom, seed 1 by default).
    pub mc_asa_m2_g: f64,
    /// Zeo++ `-sa` Monte-Carlo accessible surface area in m2/cm3.
    pub mc_asa_m2_cm3: f64,
    /// Zeo++ `-vol` Monte-Carlo accessible volume in cubic Angstrom.
    pub mc_accessible_volume: f64,
    /// Zeo++ `-vol` Monte-Carlo accessible void fraction.
    pub mc_void_fraction: f64,
    /// Zeo++ `-volpo` Monte-Carlo probe-occupiable volume in cubic Angstrom.
    pub mc_probe_occupiable_volume: f64,
    /// Monte-Carlo probe-occupiable volume per cell mass in cm3/g.
    pub mc_pov_per_mass: f64,
    /// Largest Zeo++ `-chan` channel dimensionality (0 to 3) at the probe
    /// radius.
    pub zeo_channel_dimension: usize,
    /// Number of percolating directions at `channel_probe` (0 to 3).
    pub channel_dimension: usize,
    /// Density in g/cm3.
    pub density: f64,
    /// Probe radius used for the accessible quantities.
    pub probe_radius: f64,
    /// Grid spacing used.
    pub spacing: f64,
}

/// A pore descriptor bundle with the geometric pore-size distribution.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PoreReport {
    /// Descriptor table.
    pub descriptors: PoreDescriptors,
    /// Geometric pore-size histogram.
    pub distribution: Vec<PoreSizeBin>,
}

/// Computes native PLD, LCD, ASA, accessible volume, void fraction and
/// channel dimensionality from a distance grid.
///
/// The PLD is the largest probe radius at which a connected free component
/// spans the cell in at least one direction (periodic union-find). The LCD is
/// the largest included sphere. The accessible area is the probe isosurface.
///
/// # Errors
///
/// Returns the errors of the distance grid or a non-positive option.
pub fn pore_descriptors(structure: &Structure, options: &PoreOptions) -> Result<PoreReport, Error> {
    if !options.probe_radius.is_finite() || options.probe_radius < 0.0 {
        return Err(Error::InvalidInput(
            "the probe radius must be non-negative and finite".to_owned(),
        ));
    }
    if !options.channel_probe.is_finite() || options.channel_probe < 0.0 {
        return Err(Error::InvalidInput(
            "the channel probe must be non-negative and finite".to_owned(),
        ));
    }
    let p1 = structure.p1()?;
    let snapshot = crate::platform::util::p1_structure(&p1)?;
    let radii = if options.zeo_radii {
        zeo_radii(&snapshot)?
    } else {
        default_radii(&snapshot)?
    };
    let grid = distance_grid(&snapshot, &radii, options.spacing)?;
    let cell_volume = grid.cell_volume();
    let accessible_volume = grid.accessible_volume(options.probe_radius)?;
    let void_fraction = accessible_volume / cell_volume;
    let area = accessible_surface_area(&grid, options.probe_radius);
    let mass = snapshot.cell_mass()?;
    let asa_m2_g = if mass > 0.0 {
        area / (mass * 1.660_539_066_60) * 1.0e4
    } else {
        0.0
    };
    let asa_m2_cm3 = area / cell_volume * 1.0e4;
    let pld = 2.0 * percolation_radius(&grid, None);
    let atom_count = snapshot.p1()?.atoms.len();
    let zeo = if atom_count >= 2 {
        zeo_pore_geometry(&snapshot, &radii)?
    } else {
        let included = crate::platform::porosity_refine::refined_lcd(&snapshot, &radii, &grid)?;
        ZeoPoreGeometry {
            di: included,
            df: pld,
            dif: included,
        }
    };
    let lcd = zeo.di;
    let channel_dimension = percolating_axes(&grid, options.channel_probe);
    let distribution = grid.pore_diameter(options.spacing.max(0.1))?;
    let mc = monte_carlo_porosity(
        &snapshot,
        &radii,
        &MonteCarloPorosityOptions {
            probe_radius: options.probe_radius,
            ..MonteCarloPorosityOptions::default()
        },
    )?;
    let density = snapshot.density()?;
    let grams = mass * 1.660_539_066_60e-24;
    let mc_scale = if grams > 0.0 { 1.0 / grams } else { 0.0 };
    Ok(PoreReport {
        descriptors: PoreDescriptors {
            pld,
            pld_voxel: pld,
            lcd,
            di: zeo.di,
            df: zeo.df,
            dif: zeo.dif,
            asa_m2_g,
            asa_m2_cm3,
            accessible_volume,
            void_fraction,
            mc_asa_m2_g: mc.accessible_surface_area * 1.0e-20 * mc_scale,
            mc_asa_m2_cm3: mc.accessible_surface_area / cell_volume * 1.0e4,
            mc_accessible_volume: mc.accessible_volume,
            mc_void_fraction: mc.accessible_volume / cell_volume,
            mc_probe_occupiable_volume: mc.probe_occupiable_volume,
            mc_pov_per_mass: mc.probe_occupiable_volume * 1.0e-24 * mc_scale,
            zeo_channel_dimension: mc.channel_dimension,
            channel_dimension,
            density,
            probe_radius: options.probe_radius,
            spacing: options.spacing,
        },
        distribution,
    })
}
