//! The `spacegroup` command family.

use clap::Subcommand;

use xtalforge::symmetry::{SpaceGroup, SpaceGroupFilter, catalogue};

use crate::{Cli, CliError};

/// Prints one space group and its operations.
///
/// # Errors
///
/// Returns [`CliError`] when the symbol or number is unknown.
pub(crate) fn show(cli: &Cli, text: &str) -> Result<(), CliError> {
    let report = xtalforge::analysis::spacegroup_report(text).map_err(CliError::core)?;
    if cli.json {
        println!(
            "{}",
            serde_json::to_string(&report).map_err(|error| {
                CliError::new(
                    "json_error",
                    format!("could not serialize the space group: {error}"),
                )
            })?
        );
    } else {
        println!(
            "{} (No. {}, Hall {}, setting {})",
            report.hm_short, report.number, report.hall_number, report.setting
        );
        println!(
            "point group {} / {} / {} ({})",
            report.point_group, report.schoenflies, report.bravais, report.laue_class
        );
        println!(
            "system {} / {} centering {} operations {}",
            report.crystal_system,
            report.lattice_system,
            report.centering,
            report.operations.len()
        );
        for operation in &report.operations {
            println!("  {operation}");
        }
        for wyckoff in &report.wyckoffs {
            println!(
                "  {} {} {} {}",
                wyckoff.letter, wyckoff.multiplicity, wyckoff.site_symmetry, wyckoff.coordinates
            );
        }
        println!(
            "systematic absences on {}: {}",
            report.reflection_conditions.probe,
            report.reflection_conditions.absent.len()
        );
    }
    Ok(())
}

/// Lists catalogue entries matching the filters.
///
/// # Errors
///
/// Returns [`CliError`] when the catalogue cannot be built.
pub(crate) fn list(
    cli: &Cli,
    crystal_system: Option<&str>,
    centering: Option<char>,
    point_group: Option<&str>,
) -> Result<(), CliError> {
    let groups = catalogue(SpaceGroupFilter {
        crystal_system,
        centering,
        point_group,
    })
    .map_err(CliError::core)?;
    if cli.json {
        let items: Vec<_> = groups
            .iter()
            .map(|group| {
                serde_json::json!({
                    "number": group.number,
                    "hall_number": group.hall_number,
                    "hm_short": group.hm_short,
                    "setting": group.setting,
                    "centering": group.centering.to_string(),
                    "point_group": group.point_group,
                })
            })
            .collect();
        println!("{}", serde_json::json!(items));
    } else {
        for group in groups {
            println!(
                "{:>3} {:>3} {:<14} {:<10} {:>1} {}",
                group.number,
                group.hall_number,
                group.hm_short,
                group.point_group,
                group.centering,
                group.setting
            );
        }
    }
    Ok(())
}

/// Searches the catalogue by number, H-M symbol or Hall symbol substring.
///
/// # Errors
///
/// Returns [`CliError`] when the catalogue cannot be built.
pub(crate) fn search(cli: &Cli, text: &str) -> Result<(), CliError> {
    let wanted = normalize(text);
    let groups: Vec<SpaceGroup> = catalogue(SpaceGroupFilter::default())
        .map_err(CliError::core)?
        .into_iter()
        .filter(|group| {
            normalize(&group.hm_short).contains(&wanted)
                || normalize(&group.hall_symbol).contains(&wanted)
                || group.number.to_string() == wanted
        })
        .collect();
    if cli.json {
        println!(
            "{}",
            serde_json::json!(
                groups
                    .iter()
                    .map(|group| serde_json::json!({
                        "number": group.number,
                        "hall_number": group.hall_number,
                        "hm_short": group.hm_short,
                        "hall_symbol": group.hall_symbol,
                    }))
                    .collect::<Vec<_>>()
            )
        );
    } else {
        for group in groups {
            println!(
                "{:>3} {:>3} {:<14} {}",
                group.number, group.hall_number, group.hm_short, group.hall_symbol
            );
        }
    }
    Ok(())
}

fn normalize(text: &str) -> String {
    text.chars()
        .filter(|character| !character.is_whitespace() && *character != '_')
        .flat_map(char::to_lowercase)
        .collect()
}

#[derive(Debug, Subcommand)]
pub(crate) enum SpacegroupAction {
    /// Show one space group by symbol, Hall symbol or number.
    Show {
        /// H-M symbol, Hall symbol or number.
        symbol: String,
    },
    /// List catalogue entries.
    List {
        /// Filter by crystal system.
        #[arg(long)]
        system: Option<String>,
        /// Filter by centering letter.
        #[arg(long)]
        centering: Option<char>,
        /// Filter by point-group symbol.
        #[arg(long)]
        point_group: Option<String>,
    },
    /// Search by symbol or number substring.
    Search {
        /// Text to search for.
        text: String,
    },
}
