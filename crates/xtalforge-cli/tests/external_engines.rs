//! CLI coverage for `ff engines` and `ff external` (Task 24.14.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const WATER: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/water.xyz");

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn json(output: Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("stdout must be JSON")
}

fn scratch(name: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!(
        "xtalforge-cli-external-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).expect("scratch directory");
    path
}

#[cfg(unix)]
fn fake_engine(directory: &Path, name: &str, version: &str) {
    use std::os::unix::fs::PermissionsExt;

    let path = directory.join(name);
    std::fs::write(
        &path,
        format!("#!/bin/sh\nif [ \"$1\" = \"--version\" ]; then\n  echo {version:?}\n  exit 0\nfi\nexit 1\n"),
    )
    .expect("engine script");
    let mut permissions = std::fs::metadata(&path).expect("metadata").permissions();
    permissions.set_mode(0o755);
    std::fs::set_permissions(&path, permissions).expect("executable");
}

#[test]
fn ff_engines_reports_the_builtin_calculators() {
    let value = json(run(&["--json", "ff", "engines"]));
    let entries = value.as_array().expect("array");
    let names: Vec<&str> = entries
        .iter()
        .map(|entry| entry["name"].as_str().expect("name"))
        .collect();
    for expected in ["uff", "gfn0", "gfn1", "gfn2"] {
        assert!(names.contains(&expected), "missing {expected}: {names:?}");
    }
    let uff = entries
        .iter()
        .find(|entry| entry["name"] == "uff")
        .expect("UFF entry");
    assert_eq!(uff["label"], "UFF");
    assert_eq!(uff["availability"], "Available");
    let gfn2 = entries
        .iter()
        .find(|entry| entry["name"] == "gfn2")
        .expect("GFN2 entry");
    assert_eq!(gfn2["label"], "sci-form GFN2");
    assert!(
        gfn2["description"]
            .as_str()
            .is_some_and(|text| text.contains("In-process GFN2"))
    );
}

#[test]
fn ff_external_writers_match_the_rust_api() {
    let structure =
        xtalforge::io::read_xyz(&std::fs::read_to_string(WATER).expect("water fixture"))
            .expect("water parses");

    let dftb = json(run(&["--json", "ff", "external", "dftb", WATER]));
    let expected =
        xtalforge::ff::write_dftb_hsd(&structure, &xtalforge::ff::DftbOptions::default())
            .expect("DFTB+ input");
    assert_eq!(dftb["text"].as_str(), Some(expected.as_str()));

    let xtb = json(run(&["--json", "ff", "external", "xtb", WATER]));
    let expected =
        xtalforge::ff::write_xtb_input(&structure, &xtalforge::ff::XtbOptions::default())
            .expect("xTB input");
    assert_eq!(xtb["text"].as_str(), Some(expected.as_str()));

    let orca = json(run(&[
        "--json", "ff", "external", "orca", WATER, "--method", "B3LYP", "--basis", "def2-SVP",
    ]));
    let expected = xtalforge::ff::write_orca_input(
        &structure,
        &xtalforge::ff::OrcaOptions {
            method: "B3LYP".to_owned(),
            basis: "def2-SVP".to_owned(),
            ..xtalforge::ff::OrcaOptions::default()
        },
    )
    .expect("ORCA input");
    assert_eq!(orca["text"].as_str(), Some(expected.as_str()));
}

#[cfg(unix)]
#[test]
fn ff_external_probe_reports_available_and_missing_engines() {
    let directory = scratch("probe");
    fake_engine(&directory, "xtb", "xtb 6.8.0");
    fake_engine(&directory, "dftb+", "DFTB+ 25.1");
    fake_engine(&directory, "orca", "ORCA 6.0");

    for (engine, expected) in [
        ("xtb", "xtb 6.8.0"),
        ("dftb+", "DFTB+ 25.1"),
        ("orca", "ORCA 6.0"),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_xtalforge"))
            .args(["--json", "ff", "external", "probe", engine])
            .env("PATH", &directory)
            .output()
            .expect("probe runs");
        let value = json(output);
        assert_eq!(value["engine"], engine);
        let status = value["status"].as_str().expect("status");
        assert!(status.starts_with("Available"), "{engine}: {status}");
        assert!(status.contains(expected), "{engine}: {status}");
        assert!(status.contains("xtb") || status.contains("dftb+") || status.contains("orca"));
    }

    let empty = scratch("missing");
    let output = Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(["--json", "ff", "external", "probe", "xtb"])
        .env("PATH", &empty)
        .output()
        .expect("probe runs");
    let value = json(output);
    let status = value["status"].as_str().expect("status");
    assert!(status.starts_with("Missing"), "{status}");
    assert!(status.contains("was not found on PATH"), "{status}");

    let _ = std::fs::remove_dir_all(directory);
    let _ = std::fs::remove_dir_all(empty);
}

#[test]
fn ff_external_rejects_an_unknown_engine() {
    let output = run(&["--json", "ff", "external", "probe", "nope"]);
    assert!(!output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stderr).expect("error JSON on stderr");
    assert_eq!(value["error"]["code"], "invalid_input");
    assert_eq!(value["error"]["category"], "input");
    assert!(
        value["error"]["message"]
            .as_str()
            .is_some_and(|text| text.contains("unknown engine")),
        "{value}"
    );
}
