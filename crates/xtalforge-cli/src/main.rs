//! Command-line interface for `xtalforge`.
//!
//! Phase 1 provides structure input and conversion, supercells, slabs,
//! connectivity reports and geometry queries. Every command accepts the global
//! flags, emits one JSON value in `--json` mode and reports runtime failures
//! with exit code 3.

mod actions;
mod agent_commands;
mod analysis_commands;
mod analyze;
mod args;
mod basic;
mod build;
mod build_structures;
mod commands_extra;
mod convert;
mod dispatch;
mod docs_commands;
mod doctor;
mod engine_bridge_commands;
mod engine_commands;
mod feature_args;
mod feature_commands;
mod feature_defects;
mod feature_edits;
mod feature_local;
mod feature_mechanics;
mod feature_surfaces;
mod fetch_commands;
mod ff_args;
mod ff_commands;
mod format;
mod generate_args;
mod generate_commands;
mod generate_search_commands;
mod input;
mod limits;
mod measure;
mod mesh;
mod ml_args;
mod ml_commands;
mod model_commands;
mod module_commands;
mod mof_adsorption_commands;
mod mof_commands;
mod mof_platform_commands;
mod mof_pores_command;
mod molecule_commands;
mod output;
mod phase19_commands;
mod powder_commands;
mod powder_index_command;
mod provenance_commands;
mod pxrd;
mod spacegroup;
mod symmetry;
mod symmetry_analysis;
mod workflow_commands;

use clap::Parser;
use std::process::ExitCode;

use args::Command;
use limits::Limits;

/// Exit code used for every runtime failure.
const ERROR_EXIT_CODE: u8 = 3;

#[derive(Debug, Parser)]
#[command(
    name = "xtalforge",
    version,
    about = "Build, manipulate, analyse and export crystal structures",
    disable_help_subcommand = true
)]
struct Cli {
    /// Emit machine-readable JSON instead of human-readable text.
    #[arg(long, global = true)]
    json: bool,
    /// Suppress headers and non-essential output.
    #[arg(long, global = true)]
    quiet: bool,
    /// Turn loss warnings into errors.
    #[arg(long, global = true)]
    strict: bool,
    /// Worker threads for the algorithms that have a parallel path.
    #[arg(long, global = true, value_name = "N")]
    threads: Option<usize>,
    /// Limit policy used by the size checks.
    #[arg(long, global = true, value_enum, default_value_t = Limits::Standard)]
    limits: Limits,
    /// Override the space-group symbol read from every input structure.
    #[arg(long, global = true, value_name = "SYMBOL")]
    spacegroup: Option<String>,
    #[command(subcommand)]
    command: Command,
}

#[derive(Debug)]
pub(crate) struct CliError {
    pub(crate) code: &'static str,
    pub(crate) category: &'static str,
    pub(crate) message: String,
}

/// Category derived from a stable error code when the originating crate is
/// not available to carry its own [`xtalforge::core::Error::category`].
fn category_for_code(code: &str) -> &'static str {
    match code {
        "invalid_input" | "invalid_argument" | "unknown_verb" | "unknown_document"
        | "no_document" | "io" | "io_error" | "typing" | "unknown_element" | "unknown_type"
        | "topology" | "unknown_calculator" | "unknown_topology" | "unknown_block"
        | "unknown_preset" | "unknown_override" | "workflow_parse" | "workflow_invalid"
        | "workflow_version" | "inputs" | "checkpoint" => "input",
        "limit_exceeded" => "limit",
        "quantum" | "engine_parse" | "engine_missing" | "engine_job" | "engine_unavailable" => {
            "engine"
        }
        "symmetry" => "numerical",
        "unsupported" => "unsupported",
        _ => "internal",
    }
}

impl CliError {
    pub(crate) fn new(code: &'static str, message: impl Into<String>) -> Self {
        Self {
            code,
            category: category_for_code(code),
            message: message.into(),
        }
    }

    pub(crate) fn input(message: impl Into<String>) -> Self {
        Self {
            code: "invalid_input",
            category: "input",
            message: message.into(),
        }
    }

    pub(crate) fn core(error: xtalforge::core::Error) -> Self {
        Self {
            code: error.code(),
            category: error.category(),
            message: error.message(),
        }
    }

    pub(crate) fn ff(error: xtalforge::ff::Error) -> Self {
        Self {
            code: error.code(),
            category: error.category(),
            message: error.message(),
        }
    }

    pub(crate) fn analysis(error: xtalforge::analysis::Error) -> Self {
        Self::core(error)
    }

    pub(crate) fn mof(error: xtalforge::mof::Error) -> Self {
        Self {
            code: error.code(),
            category: error.category(),
            message: error.message(),
        }
    }
}

/// Exit status of a process whose output pipe closed (128 + SIGPIPE).
const BROKEN_PIPE_EXIT_CODE: i32 = 141;

/// Ends quietly when standard output is a closed pipe (`xtalforge ... | head`).
///
/// `println!` panics on a broken pipe; without this hook the CLI printed a
/// panic message and a backtrace hint for a normal shell pipeline. Every other
/// panic keeps the default report.
fn install_broken_pipe_hook() {
    let default = std::panic::take_hook();
    std::panic::set_hook(Box::new(move |info| {
        let message = info
            .payload()
            .downcast_ref::<String>()
            .map(String::as_str)
            .or_else(|| info.payload().downcast_ref::<&str>().copied())
            .unwrap_or("");
        if message.contains("failed printing to stdout") && message.contains("Broken pipe") {
            std::process::exit(BROKEN_PIPE_EXIT_CODE);
        }
        default(info);
    }));
}

fn main() -> ExitCode {
    install_broken_pipe_hook();
    let cli = Cli::parse();
    input::set_spacegroup_override(cli.spacegroup.clone());
    let options = xtalforge::core::ParallelOptions::new(cli.threads);
    let result = options
        .install(|| dispatch::run(&cli))
        .unwrap_or_else(|message| Err(CliError::new("thread_pool", message)));
    match result {
        Ok(()) => ExitCode::SUCCESS,
        Err(error) => {
            dispatch::report_error(&cli, &error);
            ExitCode::from(ERROR_EXIT_CODE)
        }
    }
}
