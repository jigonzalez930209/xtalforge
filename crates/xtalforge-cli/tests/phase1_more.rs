//! Integration tests for the Phase 1 help, mesh and build commands.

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

#[test]
fn help_lists_the_phase_one_commands() {
    let output = run(&["--help"]);
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).expect("stdout is UTF-8");
    for command in [
        "convert",
        "supercell",
        "slab",
        "bonds",
        "rings",
        "groups",
        "neighbors",
        "distance",
        "angle",
        "torsion",
    ] {
        assert!(text.contains(command), "help is missing {command}");
    }
}

#[test]
fn strict_conversion_rejects_lossy_formats() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let output = run(&[
        "--strict",
        "convert",
        &path.to_string_lossy(),
        "--format",
        "xyz",
    ]);
    assert_eq!(output.status.code(), Some(3));
    let text = String::from_utf8(output.stderr).expect("stderr is UTF-8");
    assert!(text.contains("loses"));
}

#[test]
fn mesh_writes_ascii_stl() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let output = run(&["mesh", &path.to_string_lossy(), "--style", "space-fill"]);
    assert!(output.status.success());
    let text = String::from_utf8(output.stdout).expect("stdout is UTF-8");
    assert!(text.starts_with("solid"));
    assert!(text.contains("facet normal"));
    assert!(text.contains("endsolid"));
}

#[test]
fn mesh_scene_emits_full_geometry() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let output = run(&["mesh", &path.to_string_lossy(), "--scene"]);
    assert!(output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stdout).expect("scene JSON must parse");
    assert_eq!(
        value["atoms"].as_array().expect("atoms").len(),
        8,
        "Si has eight P1 atoms"
    );
    assert_eq!(
        value["cell_edges"].as_array().expect("cell edges").len(),
        12
    );
    let atom = &value["atoms"][0];
    assert!(atom["element"].as_str().is_some());
    assert_eq!(atom["position"].as_array().expect("position").len(), 3);
    assert!(atom["radius"].as_f64().unwrap_or(0.0) > 0.0);
}

#[test]
fn pxrd_writes_xy_points_and_reflections() {
    let path = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif");
    let output = run(&[
        "--json",
        "pxrd",
        &path.to_string_lossy(),
        "--max-two-theta",
        "60",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert!(
        !value["reflections"]
            .as_array()
            .expect("reflections")
            .is_empty()
    );
    assert!(value["points"].as_array().expect("points").len() > 100);
}

#[test]
fn build_graphene_and_nanotube() {
    let output = run(&["--json", "build", "graphene", "2", "2", "--layers", "2"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(
        value["structure"]["sites"].as_array().expect("sites").len(),
        16
    );
    let output = run(&["--json", "build", "nanotube", "5", "5", "--length", "2"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert!(
        !value["structure"]["sites"]
            .as_array()
            .expect("sites")
            .is_empty()
    );
}
