//! Recorded real DFTB+ and xTB runs, ASE agreement and in-process GFN
//! comparisons (Task 24.7.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fs;
use std::path::{Path, PathBuf};

use serde_json::Value;
use xtalforge_core::Structure;
#[cfg(any(feature = "sci-form", unix))]
use xtalforge_ff::Calculator;
use xtalforge_ff::{
    DftbOptions, HARTREE_TO_EV, XtbOptions, parse_dftb_output, parse_xtb_output, write_dftb_gen,
    write_dftb_hsd, write_xtb_input,
};
#[cfg(feature = "sci-form")]
use xtalforge_ff::{QuantumMethod, adapter};
use xtalforge_io::{read_cif, read_xyz};
use xtalforge_testkit::ReferenceFile;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn read_text(repository: &Path, relative: &str) -> String {
    fs::read_to_string(repository.join(relative)).expect("fixture text")
}

fn structure(repository: &Path, relative: &str) -> Structure {
    let text = read_text(repository, relative);
    if relative.ends_with(".cif") {
        read_cif(&text).expect("CIF fixture")
    } else {
        read_xyz(&text).expect("XYZ fixture")
    }
}

fn arrays(value: &Value) -> &[Value] {
    value.as_array().expect("array")
}

fn matrix(value: &Value) -> Vec<Vec<f64>> {
    arrays(value)
        .iter()
        .map(|row| {
            arrays(row)
                .iter()
                .map(|entry| entry.as_f64().expect("number"))
                .collect()
        })
        .collect()
}

fn close(actual: f64, expected: f64, tolerance: f64, context: &str) {
    let scale = actual.abs().max(expected.abs()).max(1.0);
    assert!(
        (actual - expected).abs() <= tolerance * scale,
        "{context}: {actual} != {expected} (tolerance {tolerance})"
    );
}

fn check_result(
    energy: f64,
    forces: &[[f64; 3]],
    case: &Value,
    energy_key: &str,
    forces_key: &str,
    tolerance: f64,
    context: &str,
) {
    close(
        energy,
        case[energy_key].as_f64().expect("energy"),
        tolerance,
        &format!("{context} energy"),
    );
    let expected = matrix(&case[forces_key]);
    assert_eq!(forces.len(), expected.len(), "{context} force rows");
    for (index, (actual, expected)) in forces.iter().zip(&expected).enumerate() {
        for axis in 0..3 {
            close(
                actual[axis],
                expected[axis],
                tolerance,
                &format!("{context} force[{index}][{axis}]"),
            );
        }
    }
}

#[test]
fn recorded_dftb_and_xtb_runs_match_the_engines_and_ase() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/external_engines.json"))
            .expect("fixture");
    reference.verify_inputs(&repository).expect("input digests");
    let engine_tolerance = reference
        .tolerance("engine_relative")
        .expect("engine tolerance");
    let ase_tolerance = reference.tolerance("ase_relative").expect("ASE tolerance");
    assert_eq!(engine_tolerance, 1e-12);
    assert_eq!(ase_tolerance, 1e-7);
    let mut dftb_cases = 0usize;
    let mut xtb_cases = 0usize;
    for case in &reference.cases {
        let kind = case["kind"].as_str().expect("kind");
        let name = case["name"].as_str().expect("name");
        let model = structure(&repository, case["structure"].as_str().expect("structure"));
        let expected_atoms = model.p1().expect("P1").n_atoms();
        match kind {
            "dftb_run" => {
                let detailed = read_text(
                    &repository,
                    case["detailed_out"].as_str().expect("detailed.out"),
                );
                let parsed = parse_dftb_output(&detailed).expect("DFTB output");
                assert_eq!(parsed.forces.len(), expected_atoms, "{name} force rows");
                check_result(
                    parsed.energy,
                    &parsed.forces,
                    case,
                    "energy_eV",
                    "forces_eV_per_A",
                    engine_tolerance,
                    &format!("DFTB {name} raw"),
                );
                check_result(
                    parsed.energy,
                    &parsed.forces,
                    case,
                    "ase_energy_eV",
                    "ase_forces_eV_per_A",
                    ase_tolerance,
                    &format!("DFTB {name} ASE"),
                );
                let hsd = write_dftb_hsd(&model, &DftbOptions::default()).expect("HSD");
                let generated = write_dftb_gen(&model).expect("GEN");
                assert_eq!(
                    hsd,
                    read_text(&repository, case["input_hsd"].as_str().expect("HSD")),
                    "{name} HSD input"
                );
                assert_eq!(
                    generated,
                    read_text(&repository, case["input_gen"].as_str().expect("GEN")),
                    "{name} GEN input"
                );
                dftb_cases += 1;
            }
            "xtb_run" => {
                let stdout = read_text(&repository, case["stdout"].as_str().expect("stdout"));
                let gradient = read_text(&repository, case["gradient"].as_str().expect("gradient"));
                let combined = format!("{stdout}\n{gradient}");
                let parsed = parse_xtb_output(&combined).expect("xTB output");
                assert_eq!(parsed.forces.len(), expected_atoms, "{name} force rows");
                check_result(
                    parsed.energy,
                    &parsed.forces,
                    case,
                    "energy_eV",
                    "forces_eV_per_A",
                    engine_tolerance,
                    &format!("xTB {name} raw"),
                );
                let coord = write_xtb_input(&model, &XtbOptions::default()).expect("xTB input");
                assert_eq!(
                    coord,
                    read_text(&repository, case["input_coord"].as_str().expect("coord")),
                    "{name} xTB coord input"
                );
                xtb_cases += 1;
            }
            "gfn" => {}
            other => panic!("unknown case kind {other}"),
        }
    }
    assert_eq!(dftb_cases, 4);
    assert_eq!(xtb_cases, 5);
}

#[cfg(feature = "sci-form")]
#[test]
fn in_process_gfn_energies_match_the_recorded_xtb_binary() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/external_engines.json"))
            .expect("fixture");
    let tolerance = reference.tolerance("gfn_eh").expect("GFN tolerance");
    assert_eq!(tolerance, 1e-6);
    let mut checked = 0usize;
    for case in &reference.cases {
        if case["kind"] != "gfn" {
            continue;
        }
        let name = case["name"].as_str().expect("name");
        let molecule = structure(&repository, case["structure"].as_str().expect("structure"));
        for (method, key) in [
            (QuantumMethod::Gfn0, "gfn0_eh"),
            (QuantumMethod::Gfn1, "gfn1_eh"),
            (QuantumMethod::Gfn2, "gfn2_eh"),
        ] {
            let energy_ev = adapter(method)
                .expect("adapter")
                .energy(&molecule)
                .expect("GFN energy");
            let energy_eh = energy_ev / HARTREE_TO_EV;
            let expected = case[key].as_f64().expect("reference energy");
            assert!(
                (energy_eh - expected).abs() <= tolerance,
                "{name} {}: {energy_eh} Eh != {expected} Eh (difference {:.3e})",
                method.name(),
                (energy_eh - expected).abs()
            );
        }
        checked += 1;
    }
    assert_eq!(checked, 20);
}

#[cfg(unix)]
fn script(path: &Path, body: &str) {
    use std::os::unix::fs::PermissionsExt;
    fs::write(path, format!("#!/bin/sh\n{body}\n")).expect("script");
    let mut permissions = fs::metadata(path).expect("metadata").permissions();
    permissions.set_mode(0o755);
    fs::set_permissions(path, permissions).expect("executable");
}

#[cfg(unix)]
#[test]
fn calculators_drive_the_recorded_engine_outputs() {
    use xtalforge_ff::{DftbCalculator, XtbCalculator};

    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/external_engines.json"))
            .expect("fixture");
    let engine_tolerance = reference.tolerance("engine_relative").expect("tolerance");
    let scratch = std::env::temp_dir().join(format!(
        "xtalforge-validation-engines-{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&scratch);
    fs::create_dir_all(&scratch).expect("scratch");
    let mut dftb_checked = 0usize;
    let mut xtb_checked = 0usize;
    for case in &reference.cases {
        let kind = case["kind"].as_str().expect("kind");
        let name = case["name"].as_str().expect("name");
        let model = structure(&repository, case["structure"].as_str().expect("structure"));
        if kind == "dftb_run" {
            let output = repository.join(case["detailed_out"].as_str().expect("detailed.out"));
            let program = scratch.join(format!("{name}-dftb.sh"));
            script(
                &program,
                &format!(
                    "test -f dftb_in.hsd || exit 3\n\
                     test -f geometry.gen || exit 4\n\
                     grep -q 'WriteResultsTag = Yes' dftb_in.hsd || exit 5\n\
                     cp {:?} detailed.out || exit 6\n",
                    output.to_string_lossy()
                ),
            );
            let calculator =
                DftbCalculator::new(DftbOptions::default()).with_program(program.to_string_lossy());
            let result = calculator.run(&model).expect("DFTB calculator");
            check_result(
                result.energy,
                &result.forces,
                case,
                "energy_eV",
                "forces_eV_per_A",
                engine_tolerance,
                &format!("DFTB calculator {name}"),
            );
            dftb_checked += 1;
        } else if kind == "xtb_run" {
            let stdout = repository.join(case["stdout"].as_str().expect("stdout"));
            let gradient = repository.join(case["gradient"].as_str().expect("gradient"));
            let program = scratch.join(format!("{name}-xtb.sh"));
            script(
                &program,
                &format!(
                    "test -f coord.xyz || exit 3\n\
                     saw_grad=0\n\
                     for argument in \"$@\"; do [ \"$argument\" = \"--grad\" ] && saw_grad=1; done\n\
                     [ \"$saw_grad\" = 1 ] || exit 4\n\
                     cat {:?} || exit 5\n\
                     cp {:?} gradient || exit 6\n",
                    stdout.to_string_lossy(),
                    gradient.to_string_lossy()
                ),
            );
            let calculator =
                XtbCalculator::new(XtbOptions::default()).with_program(program.to_string_lossy());
            let (energy, forces) = calculator.energy_forces(&model).expect("xTB calculator");
            check_result(
                energy,
                &forces,
                case,
                "energy_eV",
                "forces_eV_per_A",
                engine_tolerance,
                &format!("xTB calculator {name}"),
            );
            xtb_checked += 1;
        }
    }
    assert_eq!(dftb_checked, 4);
    assert_eq!(xtb_checked, 5);
    let _ = fs::remove_dir_all(&scratch);
}
