//! The `ff` command family: energies, optimizers, charges and vibrations.

use serde_json::json;
use xtalforge::ff::{
    Calculator, CalculatorOptions, ChargeOptions, HessianOptions, IrOptions, Minimizer,
    OptimizeOptions, ThermoOptions, UffModel, eqeq_charges, hessian, ir_spectrum, minimize,
    qeq_charges, thermochemistry, vibrational_modes,
};

use crate::engine_commands;
use crate::format::StructureFormat;
use crate::{Cli, CliError, input, output};

pub(crate) use crate::ff_args::FfAction;

/// Runs one `ff` action.
///
/// # Errors
///
/// Returns [`CliError`] for read, calculator or output failures.
pub(crate) fn run(cli: &Cli, action: &FfAction) -> Result<(), CliError> {
    match action {
        FfAction::Energy { path, engine } => energy(cli, path, engine),
        FfAction::Optimize {
            path,
            minimizer,
            max_steps,
            force_tolerance,
            cell,
            out,
            format,
            engine,
        } => optimize(
            cli,
            path,
            minimizer,
            *max_steps,
            *force_tolerance,
            *cell,
            out.as_deref(),
            *format,
            engine,
        ),
        FfAction::Charges {
            path,
            method,
            total_charge,
        } => charges(cli, path, method, *total_charge),
        FfAction::Vibrations { path, step, engine } => vibrations(cli, path, *step, engine),
        FfAction::Raman {
            path,
            tensors,
            fwhm,
            engine,
        } => crate::phase19_commands::raman(cli, path, tensors, *fwhm, engine),
        FfAction::IrBorn {
            path,
            born,
            fwhm,
            engine,
        } => crate::phase19_commands::ir_born(cli, path, born, *fwhm, engine),
        FfAction::Ir { path, fwhm, engine } => ir(cli, path, *fwhm, engine),
        FfAction::Selection {
            path,
            tolerance,
            engine,
        } => selection(cli, path, *tolerance, engine),
        FfAction::Thermo {
            path,
            temperature,
            pressure,
            engine,
        } => thermo(cli, path, *temperature, *pressure, engine),
        FfAction::Types { path } => types(cli, path),
        FfAction::Prepare {
            path,
            no_minimize,
            no_charges,
            ewald,
            vibrations,
            merge_duplicates,
            order_disorder,
            remove_solvent,
            hydrogens,
            check_close_contacts,
            check_charge_balance,
            engine,
        } => {
            let options = xtalforge::ff::PrepareOptions {
                minimize: !*no_minimize,
                charges: !*no_charges,
                ewald: *ewald,
                vibrations: *vibrations,
                merge_duplicates: *merge_duplicates,
                order_disorder: *order_disorder,
                remove_solvent: *remove_solvent,
                hydrogens: *hydrogens,
                check_close_contacts: *check_close_contacts,
                check_charge_balance: *check_charge_balance,
                ..xtalforge::ff::PrepareOptions::default()
            };
            engine_commands::prepare(cli, path, &options, engine)
        }
        FfAction::External { action } => engine_commands::external(cli, action),
        FfAction::Engines => engines(cli),
    }
}

pub(crate) fn calculator(engine: &str) -> Result<Box<dyn Calculator>, CliError> {
    let registry = xtalforge::ff::CalculatorRegistry::builtin();
    let name = engine.trim().to_ascii_lowercase();
    registry
        .build(&name, &CalculatorOptions::default())
        .map_err(CliError::ff)
}

fn energy(cli: &Cli, path: &str, engine: &str) -> Result<(), CliError> {
    let structure = input::read_structure_path(path).map_err(CliError::core)?;
    let calculator = calculator(engine)?;
    let name = calculator.name();
    let energy = calculator.energy(&structure).map_err(CliError::ff)?;
    if cli.json {
        println!("{}", json!({"calculator": name, "energy": energy}));
    } else {
        println!("{name} energy {energy:.9} eV");
    }
    Ok(())
}

#[allow(clippy::too_many_arguments)]
fn optimize(
    cli: &Cli,
    path: &str,
    minimizer: &str,
    max_steps: usize,
    force_tolerance: f64,
    cell: bool,
    out: Option<&str>,
    format: Option<StructureFormat>,
    engine: &str,
) -> Result<(), CliError> {
    let structure = input::read_structure_path(path).map_err(CliError::core)?;
    let minimizer = match minimizer {
        "fire" => Minimizer::Fire,
        "lbfgs" => Minimizer::Lbfgs,
        other => {
            return Err(CliError::input(format!(
                "unknown minimizer {other:?}; use fire or lbfgs"
            )));
        }
    };
    let options = OptimizeOptions {
        max_steps,
        force_tolerance,
        cell,
        ..OptimizeOptions::default()
    };
    let result =
        minimize(&*calculator(engine)?, &structure, &options, minimizer).map_err(CliError::ff)?;
    if out.is_some() {
        return output::emit_structure(cli, &result.structure, out, format);
    }
    if cli.json {
        println!(
            "{}",
            json!({
                "energy": result.energy,
                "max_force": result.max_force,
                "steps": result.steps,
                "converged": result.converged,
            })
        );
    } else {
        println!(
            "{} after {} steps: E = {:.9} eV, max force {:.6} eV/A, converged {}",
            if cell { "variable-cell" } else { "fixed-cell" },
            result.steps,
            result.energy,
            result.max_force,
            result.converged
        );
        print!(
            "{}",
            xtalforge::io::write_structure(&result.structure, "cif").map_err(CliError::core)?
        );
    }
    Ok(())
}

fn charges(cli: &Cli, path: &str, method: &str, total_charge: f64) -> Result<(), CliError> {
    let structure = input::read_structure_path(path).map_err(CliError::core)?;
    let options = match method {
        "eqeq" => ChargeOptions {
            total_charge,
            ..ChargeOptions::eqeq()
        },
        _ => ChargeOptions {
            total_charge,
            ..ChargeOptions::default()
        },
    };
    let charges = match method {
        "qeq" => qeq_charges(&structure, &options),
        "eqeq" => eqeq_charges(&structure, &options),
        "eeq" => xtalforge::ff::eeq_charges(&structure, &options),
        other => {
            return Err(CliError::input(format!(
                "unknown charge method {other:?}; use qeq, eqeq or eeq"
            )));
        }
    }
    .map_err(CliError::ff)?;
    if cli.json {
        println!(
            "{}",
            json!({
                "method": method,
                "total": charges.total,
                "per_atom": charges.per_atom,
            })
        );
    } else {
        println!("{method}: total charge {:.6}", charges.total);
        for (index, charge) in charges.per_atom.iter().enumerate() {
            println!("  atom {index}: {charge:.6}");
        }
    }
    Ok(())
}

fn modes_for(
    path: &str,
    step: f64,
    engine: &str,
) -> Result<(xtalforge::core::Structure, xtalforge::ff::VibrationalModes), CliError> {
    let structure = input::read_structure_path(path).map_err(CliError::core)?;
    let p1 = xtalforge::symmetry::to_p1(&structure).map_err(CliError::core)?;
    let options = HessianOptions {
        step,
        ..HessianOptions::default()
    };
    let matrix = hessian(&*calculator(engine)?, &p1, &options).map_err(CliError::ff)?;
    let modes = vibrational_modes(&matrix, &p1, &options).map_err(CliError::ff)?;
    Ok((p1, modes))
}

fn vibrations(cli: &Cli, path: &str, step: f64, engine: &str) -> Result<(), CliError> {
    let (_, modes) = modes_for(path, step, engine)?;
    if cli.json {
        println!(
            "{}",
            json!({
                "frequencies": modes.frequencies,
                "zero_modes": modes.zero_modes,
                "imaginary": modes.imaginary,
            })
        );
    } else {
        for (index, frequency) in modes.frequencies.iter().enumerate() {
            println!("mode {index}: {frequency:.3} cm^-1");
        }
    }
    Ok(())
}

fn selection(cli: &Cli, path: &str, tolerance: f64, engine: &str) -> Result<(), CliError> {
    let (structure, modes) = modes_for(path, 0.005, engine)?;
    let rules =
        xtalforge::ff::selection_rules(&structure, &modes, tolerance).map_err(CliError::ff)?;
    if cli.json {
        println!(
            "{}",
            json!({
                "point_group": rules.point_group,
                "order": rules.order,
                "has_inversion": rules.has_inversion,
                "ir_active": rules.ir_active,
                "raman_active": rules.raman_active,
                "mutual_exclusion": rules.mutual_exclusion,
                "activities": rules.activities,
            })
        );
    } else {
        println!(
            "{} (order {}): {} IR-active, {} Raman-active, mutual exclusion {}",
            rules.point_group,
            rules.order,
            rules.ir_active,
            rules.raman_active,
            rules.mutual_exclusion
        );
        for activity in &rules.activities {
            println!(
                "mode {}: IR {}, Raman {}",
                activity.mode, activity.ir, activity.raman
            );
        }
    }
    Ok(())
}

fn ir(cli: &Cli, path: &str, fwhm: f64, engine: &str) -> Result<(), CliError> {
    let (p1, modes) = modes_for(path, 0.005, engine)?;
    let spectrum = ir_spectrum(
        &p1,
        &modes,
        &IrOptions {
            fwhm,
            ..IrOptions::default()
        },
    )
    .map_err(CliError::ff)?;
    if cli.json {
        println!(
            "{}",
            json!({
                "peaks": spectrum.peaks.iter().map(|peak| json!({
                    "mode": peak.mode,
                    "frequency": peak.frequency,
                    "intensity": peak.intensity,
                })).collect::<Vec<_>>(),
                "points": spectrum.points,
            })
        );
    } else {
        for peak in &spectrum.peaks {
            println!(
                "mode {}: {:.3} cm^-1, {:.3} km/mol",
                peak.mode, peak.frequency, peak.intensity
            );
        }
    }
    Ok(())
}

fn thermo(
    cli: &Cli,
    path: &str,
    temperature: f64,
    pressure: f64,
    engine: &str,
) -> Result<(), CliError> {
    let (_, modes) = modes_for(path, 0.005, engine)?;
    let result = thermochemistry(
        &modes.frequencies,
        &ThermoOptions {
            temperature,
            pressure,
        },
    )
    .map_err(CliError::ff)?;
    if cli.json {
        println!(
            "{}",
            json!({
                "temperature": temperature,
                "pressure": pressure,
                "zpe": result.zpe,
                "thermal_u": result.thermal_u,
                "thermal_h": result.thermal_h,
                "entropy": result.entropy,
                "gibbs": result.gibbs,
            })
        );
    } else {
        println!("T = {temperature} K, p = {pressure} bar");
        println!("ZPE {:.6} eV", result.zpe);
        println!("U {:.6} eV, H {:.6} eV", result.thermal_u, result.thermal_h);
        println!("S {:.6} eV/K, G {:.6} eV", result.entropy, result.gibbs);
    }
    Ok(())
}

fn types(cli: &Cli, path: &str) -> Result<(), CliError> {
    let structure = input::read_structure_path(path).map_err(CliError::core)?;
    let model = UffModel::build(&structure, CalculatorOptions::default()).map_err(CliError::ff)?;
    if cli.json {
        let types: Vec<serde_json::Value> = model
            .typing()
            .types
            .iter()
            .enumerate()
            .map(|(atom, entry)| {
                json!({
                    "atom": atom,
                    "type": entry.name,
                    "confidence": format!("{:?}", entry.confidence),
                    "reason": entry.reason,
                })
            })
            .collect();
        println!("{}", json!(types));
    } else {
        for (atom, typing) in model.typing().types.iter().enumerate() {
            println!("atom {atom}: {} ({})", typing.name, typing.reason);
        }
    }
    Ok(())
}

fn engines(cli: &Cli) -> Result<(), CliError> {
    let registry = xtalforge::ff::builtin_registry();
    let infos: Vec<serde_json::Value> = registry
        .infos()
        .map(|info| {
            json!({
                "name": info.name,
                "label": info.label,
                "description": info.description,
                "availability": format!("{:?}", info.availability),
            })
        })
        .collect();
    if cli.json {
        println!("{}", json!(infos));
    } else {
        for info in registry.infos() {
            println!(
                "{:<10} {} — {} ({:?})",
                info.name, info.label, info.description, info.availability
            );
        }
    }
    Ok(())
}
