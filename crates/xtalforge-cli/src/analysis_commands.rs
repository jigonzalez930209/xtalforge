//! The `analysis` command family: porosity, nets and Zeo++.

use clap::Subcommand;
use serde_json::json;
use xtalforge::analysis::{
    RcsrIndex, ZeoOptions, default_radii, distance_grid, overlay_net, porosity_report,
    quotient_graph,
};

use crate::format::StructureFormat;
use crate::{Cli, CliError, input, output};

/// Subcommands of `xtalforge analysis`.
#[derive(Debug, Subcommand)]
pub(crate) enum AnalysisAction {
    /// Surface-distance grid and porosity numbers.
    Porosity {
        /// Input path, or `-` for standard input.
        path: String,
        /// Grid spacing in Angstrom.
        #[arg(long, default_value_t = 0.35)]
        spacing: f64,
        /// Probe radius in Angstrom.
        #[arg(long, default_value_t = 1.2)]
        probe: f64,
    },
    /// Read a CGD file and identify its nets.
    Nets {
        /// CGD file path.
        path: String,
        /// Endpoint matching tolerance.
        #[arg(long, default_value_t = 0.01)]
        tolerance: f64,
    },
    /// Run Zeo++ on a structure.
    Zeo {
        /// Input path, or `-` for standard input.
        path: String,
        /// Probe radius in Angstrom.
        #[arg(long, default_value_t = 1.2)]
        probe: f64,
        /// Number of samples.
        #[arg(long, default_value_t = 1000)]
        samples: u32,
    },
    /// Nuclear neutron powder diffraction.
    Neutron {
        /// Input structure.
        path: String,
        /// Neutron wavelength in Angstrom.
        #[arg(long, default_value_t = 1.54)]
        wavelength: f64,
        /// Sampling step in degrees.
        #[arg(long, default_value_t = 0.05)]
        step: f64,
    },
    /// Kinematic electron diffraction for a zone axis.
    Electron {
        /// Input structure.
        path: String,
        /// Zone axis `u,v,w`.
        #[arg(long, default_value = "0,0,1")]
        zone: String,
        /// Accelerating voltage in kV.
        #[arg(long, default_value_t = 200.0)]
        voltage: f64,
        /// Optional PGM image output.
        #[arg(long)]
        image: Option<String>,
    },
    /// Write a net overlay as JSON.
    Overlay {
        /// CGD file path.
        path: String,
        /// Endpoint matching tolerance.
        #[arg(long, default_value_t = 0.01)]
        tolerance: f64,
        /// Output path; defaults to standard output.
        #[arg(long, value_name = "PATH")]
        out: Option<String>,
        /// Output format for a one-net structure.
        #[arg(long, value_enum)]
        format: Option<StructureFormat>,
    },
}

/// Runs one `analysis` action.
///
/// # Errors
///
/// Returns [`CliError`] for read, analysis or output failures.
pub(crate) fn run(cli: &Cli, action: &AnalysisAction) -> Result<(), CliError> {
    match action {
        AnalysisAction::Porosity {
            path,
            spacing,
            probe,
        } => porosity(cli, path, *spacing, *probe),
        AnalysisAction::Nets { path, tolerance } => nets(cli, path, *tolerance),
        AnalysisAction::Zeo {
            path,
            probe,
            samples,
        } => zeo(cli, path, *probe, *samples),
        AnalysisAction::Neutron {
            path,
            wavelength,
            step,
        } => crate::phase19_commands::neutron(cli, path, *wavelength, *step),
        AnalysisAction::Electron {
            path,
            zone,
            voltage,
            image,
        } => crate::phase19_commands::electron(cli, path, zone, *voltage, image.as_deref()),
        AnalysisAction::Overlay {
            path,
            tolerance,
            out,
            format,
        } => overlay(cli, path, *tolerance, out.as_deref(), *format),
    }
}

fn porosity(cli: &Cli, path: &str, spacing: f64, probe: f64) -> Result<(), CliError> {
    let structure = input::read_structure_path(path).map_err(CliError::core)?;
    let radii = default_radii(&structure).map_err(CliError::analysis)?;
    let grid = distance_grid(&structure, &radii, spacing).map_err(CliError::analysis)?;
    let report = porosity_report(&structure, &radii, spacing, probe).map_err(CliError::analysis)?;
    let accessible = grid.accessible_volume(probe).map_err(CliError::analysis)?;
    let pore = grid.pore_volume();
    let surface = grid.surface_area();
    let largest = grid.largest_included_diameter();
    if cli.json {
        println!(
            "{}",
            json!({
                "spacing": spacing,
                "probe_radius": probe,
                "cell_volume": grid.cell_volume(),
                "accessible_volume": accessible,
                "pore_volume": pore,
                "surface_area": surface,
                "largest_included_diameter": largest,
                "probe_occupiable_volume": report.probe_occupiable_volume,
                "pov_per_mass": report.pov_per_mass,
                "accessible_surface_area": report.surface_area,
                "asa_per_mass": report.asa_per_mass,
                "percolating_directions": report.percolating_directions,
                "pore_limiting_diameter": report.pore_limiting_diameter,
                "pore_limiting_diameter_voxel": report.pore_limiting_diameter_voxel,
                "di": report.di,
                "df": report.df,
                "dif": report.dif,
                "mc_accessible_surface_area": report.mc_accessible_surface_area,
                "mc_asa_per_mass": report.mc_asa_per_mass,
                "mc_accessible_volume": report.mc_accessible_volume,
                "mc_probe_occupiable_volume": report.mc_probe_occupiable_volume,
                "mc_pov_per_mass": report.mc_pov_per_mass,
                "zeo_channel_dimension": report.zeo_channel_dimension,
            })
        );
    } else {
        println!("cell volume {:.3} A^3", grid.cell_volume());
        println!("accessible volume {accessible:.3} A^3 (probe {probe} A)");
        println!("pore volume {pore:.3} A^3");
        println!("surface area {surface:.3} A^2");
        println!("largest included diameter {largest:.3} A");
        println!(
            "probe-occupiable volume {:.3} A^3 ({:.6} cm^3/g)",
            report.probe_occupiable_volume, report.pov_per_mass
        );
        println!(
            "accessible surface area {:.3} A^2 ({:.6} m^2/g), percolating {:?}",
            report.surface_area, report.asa_per_mass, report.percolating_directions
        );
        println!(
            "Zeo++ D_i {:.3} D_f {:.3} D_if {:.3} A (voxel PLD {:.3} A)",
            report.di, report.df, report.dif, report.pore_limiting_diameter_voxel
        );
        println!(
            "Zeo++ MC ASA {:.3} A^2 ({:.6} m^2/g), AV {:.3} A^3, POAV {:.3} A^3 ({:.6} cm^3/g), channels {}",
            report.mc_accessible_surface_area,
            report.mc_asa_per_mass,
            report.mc_accessible_volume,
            report.mc_probe_occupiable_volume,
            report.mc_pov_per_mass,
            report.zeo_channel_dimension
        );
    }
    Ok(())
}

fn nets(cli: &Cli, path: &str, tolerance: f64) -> Result<(), CliError> {
    let text = input::read_source(path).map_err(CliError::core)?;
    let file = xtalforge::io::read_cgd(&text);
    let index = RcsrIndex::from_embedded().map_err(CliError::analysis)?;
    let mut entries = Vec::new();
    let mut display = Vec::new();
    for entry in &file.entries {
        let graph = quotient_graph(entry, tolerance).map_err(CliError::analysis)?;
        let invariants = graph.invariants();
        let identified = index.identify(&graph).map_err(CliError::analysis)?;
        let label = if identified.names.is_empty() {
            if identified.nearest.is_empty() {
                "not in the RCSR".to_owned()
            } else {
                format!("nearest: {}", identified.nearest.join(", "))
            }
        } else {
            identified.names.join(" or ")
        };
        display.push((entry.name.clone(), invariants.clone(), label));
        entries.push(json!({
            "name": entry.name,
            "nodes": invariants.nodes,
            "edges": invariants.edges,
            "cycle_rank": invariants.cycle_rank,
            "coordination": invariants.coordination,
            "identified": identified,
        }));
    }
    if cli.json {
        println!("{}", json!({"entries": entries, "problems": file.problems}));
    } else {
        for (name, invariants, label) in &display {
            println!(
                "{}: {} nodes, {} edges, rank {}, RCSR {}",
                name, invariants.nodes, invariants.edges, invariants.cycle_rank, label
            );
        }
        for problem in &file.problems {
            println!("problem: {problem}");
        }
    }
    Ok(())
}

fn zeo(cli: &Cli, path: &str, probe: f64, samples: u32) -> Result<(), CliError> {
    let structure = input::read_structure_path(path).map_err(CliError::core)?;
    let result = xtalforge::analysis::run_zeo(
        &structure,
        &ZeoOptions {
            probe_radius: probe,
            samples,
            ..ZeoOptions::default()
        },
    )
    .map_err(CliError::analysis)?;
    if cli.json {
        println!(
            "{}",
            serde_json::to_string_pretty(&result).map_err(json_error)?
        );
    } else {
        println!("pore volume {:.3} A^3", result.pore_volume);
        println!("accessible volume {:.3} A^3", result.accessible_volume);
        println!("surface area {:.3} A^2", result.surface_area);
        println!(
            "largest included sphere {:.3} A, free sphere {:.3} A",
            result.largest_included_sphere, result.largest_free_sphere
        );
    }
    Ok(())
}

fn overlay(
    cli: &Cli,
    path: &str,
    tolerance: f64,
    out: Option<&str>,
    _format: Option<StructureFormat>,
) -> Result<(), CliError> {
    let text = input::read_source(path).map_err(CliError::core)?;
    let file = xtalforge::io::read_cgd(&text);
    let Some(entry) = file.entries.first() else {
        return Err(CliError::input("the CGD file has no readable entry"));
    };
    let graph = quotient_graph(entry, tolerance).map_err(CliError::analysis)?;
    let cell = match entry.cell.as_deref() {
        Some([a, b, c, alpha, beta, gamma, ..]) => {
            let lattice =
                xtalforge::core::Lattice::from_parameters(*a, *b, *c, *alpha, *beta, *gamma)
                    .map_err(CliError::core)?;
            lattice.matrix()
        }
        _ => [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
    };
    let overlay = overlay_net(
        &graph,
        cell,
        xtalforge::analysis::OverlayStyle {
            color: [90, 90, 90],
            radius: 0.2,
        },
    );
    let text = serde_json::to_string_pretty(&overlay).map_err(json_error)?;
    if let Some(destination) = out {
        return output::write_destination(destination, &text);
    }
    if cli.json {
        println!("{text}");
    } else {
        println!(
            "{}: {} sites in a {} A cell",
            overlay.name,
            overlay.sites.len(),
            overlay.cell[0][0]
        );
    }
    Ok(())
}

fn json_error(error: serde_json::Error) -> CliError {
    CliError::new("json_error", format!("could not serialize: {error}"))
}
