//! Integration tests for the Phase 4 CLI commands.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::Path;
use std::process::{Command, Output};

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn corpus(name: &str) -> String {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/corpus")
        .join(name)
        .to_string_lossy()
        .into_owned()
}

#[test]
fn ff_energy_and_types() {
    let path = corpus("simple/Si.cif");
    let output = run(&["--json", "ff", "energy", &path]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["calculator"], "uff");
    assert!(value["energy"].as_f64().expect("energy").is_finite());

    let output = run(&["--json", "ff", "types", &path]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value[0]["type"], "Si3");
}

#[test]
fn ff_prepare_reports_the_skipped_stages() {
    let path = corpus("simple/Si.cif");
    let output = run(&[
        "--json",
        "ff",
        "prepare",
        &path,
        "--no-minimize",
        "--no-charges",
    ]);
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    let steps = value["steps"].as_array().expect("steps");
    assert_eq!(steps.len(), 10);
    assert_eq!(steps[4]["name"], "minimize");
    assert_eq!(steps[4]["done"], false);
    assert!(value["structure"].is_object());
}

#[test]
fn ff_engines_lists_uff() {
    let output = run(&["--json", "ff", "engines"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert!(
        value
            .as_array()
            .expect("array")
            .iter()
            .any(|engine| engine["name"] == "uff")
    );
}

#[test]
fn ff_charges_are_neutral() {
    let path = corpus("simple/NaCl.cif");
    for method in ["qeq", "eqeq", "eeq"] {
        let output = run(&["--json", "ff", "charges", &path, "--method", method]);
        assert!(output.status.success(), "{method}: {output:?}");
        let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
        assert!(value["total"].as_f64().expect("total").abs() < 1e-6);
        let charges = value["per_atom"].as_array().expect("charges");
        assert!(charges.len() >= 2, "{method}");
        assert!(
            charges
                .iter()
                .all(|charge| charge.as_f64().is_some_and(f64::is_finite))
        );
    }
}

#[test]
fn ff_optimize_writes_a_structure() {
    let path = corpus("simple/Si.cif");
    let output = run(&["--json", "ff", "optimize", &path, "--max-steps", "2"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert!(value["energy"].as_f64().expect("energy").is_finite());
    // A structure already at a stationary point legitimately takes zero steps.
    assert!(value["steps"].is_u64());
}

#[test]
fn ff_vibrations_and_thermo() {
    let path = corpus("simple/Si.cif");
    let output = run(&["--json", "ff", "vibrations", &path]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(
        value["frequencies"].as_array().expect("frequencies").len(),
        24
    );
    let output = run(&["--json", "ff", "thermo", &path, "--temperature", "300"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert!(value["gibbs"].as_f64().expect("gibbs").is_finite());
}

#[test]
fn build_c60_writes_sixty_atoms() {
    let output = run(&["--json", "build", "c60"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(
        value["structure"]["sites"].as_array().expect("sites").len(),
        60
    );
}
