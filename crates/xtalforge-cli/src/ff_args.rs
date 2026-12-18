//! The `ff` subcommand model.

use clap::Subcommand;

use crate::engine_commands::ExternalAction;
use crate::format::StructureFormat;

/// Subcommands of `xtalforge ff`.
#[derive(Debug, Subcommand)]
pub(crate) enum FfAction {
    /// Print the energy of a structure with a registered calculator.
    Energy {
        /// Input path, or `-` for standard input.
        path: String,
        /// Calculator: uff, gfn0, gfn1 or gfn2.
        #[arg(long, default_value = "uff")]
        engine: String,
    },
    /// Relax a structure with FIRE or L-BFGS.
    Optimize {
        /// Input path, or `-` for standard input.
        path: String,
        /// Minimizer: fire or lbfgs.
        #[arg(long, default_value = "fire")]
        minimizer: String,
        /// Maximum number of outer steps.
        #[arg(long, default_value_t = 500)]
        max_steps: usize,
        /// Force tolerance in eV/Angstrom.
        #[arg(long, default_value_t = 0.05)]
        force_tolerance: f64,
        /// Whether the cell shape and volume are variables.
        #[arg(long)]
        cell: bool,
        /// Output path; defaults to standard output.
        #[arg(long, value_name = "PATH")]
        out: Option<String>,
        /// Output format; defaults to the output extension or CIF.
        #[arg(long, value_enum)]
        format: Option<StructureFormat>,
        /// Calculator: uff, gfn0, gfn1 or gfn2.
        #[arg(long, default_value = "uff")]
        engine: String,
    },
    /// Compute QEq or EQeq charges.
    Charges {
        /// Input path, or `-` for standard input.
        path: String,
        /// Method: qeq, eqeq or eeq.
        #[arg(long, default_value = "qeq")]
        method: String,
        /// Total charge of the cell.
        #[arg(long, default_value_t = 0.0)]
        total_charge: f64,
    },
    /// Gamma-point vibrational modes.
    Vibrations {
        /// Input path, or `-` for standard input.
        path: String,
        /// Central-difference step in Angstrom.
        #[arg(long, default_value_t = 0.005)]
        step: f64,
        /// Calculator: uff, gfn0, gfn1 or gfn2.
        #[arg(long, default_value = "uff")]
        engine: String,
    },
    /// Powder-averaged Raman spectrum from an engine tensor file.
    Raman {
        /// Input structure.
        path: String,
        /// Raman tensor file.
        #[arg(long)]
        tensors: String,
        /// Line width in cm^-1.
        #[arg(long, default_value_t = 10.0)]
        fwhm: f64,
        /// Calculator: uff, gfn0, gfn1 or gfn2.
        #[arg(long, default_value = "uff")]
        engine: String,
    },
    /// IR spectrum from Born effective-charge tensors.
    IrBorn {
        /// Input structure.
        path: String,
        /// Born tensor file.
        #[arg(long)]
        born: String,
        /// Line width in cm^-1.
        #[arg(long, default_value_t = 10.0)]
        fwhm: f64,
        /// Calculator: uff, gfn0, gfn1 or gfn2.
        #[arg(long, default_value = "uff")]
        engine: String,
    },
    /// IR and Raman selection rules from the molecular point group.
    Selection {
        /// Input path, or `-` for standard input.
        path: String,
        /// Point-group tolerance in Angstrom.
        #[arg(long, default_value_t = 0.1)]
        tolerance: f64,
        /// Calculator: uff, gfn0, gfn1 or gfn2.
        #[arg(long, default_value = "uff")]
        engine: String,
    },
    /// Gamma-point IR spectrum.
    Ir {
        /// Input path, or `-` for standard input.
        path: String,
        /// Line width in cm^-1.
        #[arg(long, default_value_t = 10.0)]
        fwhm: f64,
        /// Calculator: uff, gfn0, gfn1 or gfn2.
        #[arg(long, default_value = "uff")]
        engine: String,
    },
    /// Harmonic thermochemistry at a temperature.
    Thermo {
        /// Input path, or `-` for standard input.
        path: String,
        /// Temperature in kelvin.
        #[arg(long, default_value_t = 298.15)]
        temperature: f64,
        /// Pressure in bar.
        #[arg(long, default_value_t = 1.0)]
        pressure: f64,
        /// Calculator: uff, gfn0, gfn1 or gfn2.
        #[arg(long, default_value = "uff")]
        engine: String,
    },
    /// Print the UFF atom types with their confidence.
    Types {
        /// Input path, or `-` for standard input.
        path: String,
    },
    /// Run the preparation pipeline: relax, charges, Ewald, vibrations.
    Prepare {
        /// Input path, or `-` for standard input.
        path: String,
        /// Skip the geometry relaxation.
        #[arg(long)]
        no_minimize: bool,
        /// Skip the charge equilibration.
        #[arg(long)]
        no_charges: bool,
        /// Evaluate the periodic Coulomb energy.
        #[arg(long)]
        ewald: bool,
        /// Compute the Gamma-point frequencies.
        #[arg(long)]
        vibrations: bool,
        /// Merge duplicate sites at the same position.
        #[arg(long)]
        merge_duplicates: bool,
        /// Choose one component of every disorder group.
        #[arg(long)]
        order_disorder: bool,
        /// Remove known solvent molecules from the pores.
        #[arg(long)]
        remove_solvent: bool,
        /// Add missing hydrogens from the perceived valence.
        #[arg(long)]
        hydrogens: bool,
        /// List close contacts below the clash thresholds.
        #[arg(long)]
        check_close_contacts: bool,
        /// Check that the prepared cell is neutral.
        #[arg(long)]
        check_charge_balance: bool,
        /// Calculator: uff, gfn0, gfn1 or gfn2.
        #[arg(long, default_value = "uff")]
        engine: String,
    },
    /// Probe or write inputs for an external engine.
    External {
        #[command(subcommand)]
        action: ExternalAction,
    },
    /// List the registered calculators and their availability.
    Engines,
}
