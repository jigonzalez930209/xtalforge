//! MOF pore descriptor CLI command.

use crate::feature_commands::load;
use crate::mof_platform_commands::emit_json;
use crate::{Cli, CliError};

pub(crate) fn pores(
    cli: &Cli,
    path: &str,
    spacing: f64,
    probe: f64,
    zeo_radii: bool,
) -> Result<(), CliError> {
    let report = xtalforge::mof::pore_descriptors(
        &load(path)?,
        &xtalforge::mof::PoreOptions {
            spacing,
            probe_radius: probe,
            channel_probe: probe,
            zeo_radii,
        },
    )
    .map_err(CliError::core)?;
    if cli.json {
        emit_json(&report)
    } else {
        let pores = &report.descriptors;
        println!(
            "PLD={:.3} LCD={:.3} Zeo++ D_f={:.3} D_if={:.3} ASA={:.3} m2/g ({:.3} m2/cm3) AV={:.3} VF={:.4} channels={}",
            pores.pld_voxel,
            pores.lcd,
            pores.df,
            pores.dif,
            pores.asa_m2_g,
            pores.asa_m2_cm3,
            pores.accessible_volume,
            pores.void_fraction,
            pores.channel_dimension
        );
        println!(
            "Zeo++ MC ASA={:.3} m2/g ({:.3} m2/cm3) AV={:.3} VF={:.4} POAV={:.3} ({:.4} cm3/g) channels={}",
            pores.mc_asa_m2_g,
            pores.mc_asa_m2_cm3,
            pores.mc_accessible_volume,
            pores.mc_void_fraction,
            pores.mc_probe_occupiable_volume,
            pores.mc_pov_per_mass,
            pores.zeo_channel_dimension
        );
        Ok(())
    }
}
