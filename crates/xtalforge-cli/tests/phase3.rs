//! Integration tests for the Phase 3 CLI commands (Tasks 3.7, 3.8, 3.16).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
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

fn temp_dir(name: &str) -> PathBuf {
    let directory =
        std::env::temp_dir().join(format!("xtalforge-cli-{name}-{}", std::process::id()));
    std::fs::create_dir_all(&directory).expect("temp directory");
    directory
}

#[test]
fn mof_database_read_reports_core_entries() {
    let directory = temp_dir("mof-db");
    let source = Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/external/core_mof/ABAVIJ_clean_pacman.cif");
    std::fs::copy(source, directory.join("ABAVIJ_clean_pacman.cif")).expect("copy CIF");
    let output = run(&[
        "--json",
        "mof",
        "database",
        "read",
        &directory.to_string_lossy(),
    ]);
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    let entries = value["entries"].as_array().expect("entries");
    assert_eq!(entries.len(), 1);
    assert_eq!(entries[0]["id"], "ABAVIJ_clean_pacman");
    assert_eq!(value["info"]["entries"], 1);
    let _ = std::fs::remove_dir_all(&directory);
}

#[test]
fn formats_lists_the_registry() {
    let output = run(&["--json", "formats"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    let entries = value.as_array().expect("array");
    assert!(entries.iter().any(|entry| entry["name"] == "cif"));
    assert!(entries.iter().any(|entry| entry["name"] == "lammps-data"));
    assert!(
        entries
            .iter()
            .any(|entry| entry["name"] == "pdb" && entry["read"] == true)
    );
}

#[test]
fn params_prints_a_schema() {
    let output = run(&["--json", "params", "symmetry"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(
        value["$schema"],
        "https://json-schema.org/draft/2020-12/schema"
    );
    assert_eq!(value["properties"]["symprec"]["type"], "number");
    assert_eq!(value["properties"]["symprec"]["minimum"], 1e-6);
    let output = run(&["--json", "params", "uff"]);
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(
        value["properties"]["parameter_set"]["enum"],
        serde_json::json!(["uff", "uff4mof", "uff4mof-ii"])
    );
    let output = run(&["--json", "params"]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value.as_array().expect("array").len(), 3);
}

#[test]
fn project_round_trip_through_the_cli() {
    let directory = temp_dir("project");
    let archive = directory.join("si.xtalproj");
    let output = run(&[
        "--json",
        "project",
        "pack",
        &corpus("simple/Si.cif"),
        &archive.to_string_lossy(),
    ]);
    assert!(output.status.success());
    assert!(archive.exists());
    let first = std::fs::read(&archive).expect("archive bytes");
    let second_archive = directory.join("si-again.xtalproj");
    let output = run(&[
        "--json",
        "project",
        "pack",
        &corpus("simple/Si.cif"),
        &second_archive.to_string_lossy(),
    ]);
    assert!(output.status.success());
    assert_eq!(
        first,
        std::fs::read(&second_archive).expect("second archive")
    );

    let output = run(&["--json", "project", "info", &archive.to_string_lossy()]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["formula"], "Si8");
    assert_eq!(value["n_sites"], 1);

    let extracted = directory.join("extracted");
    let output = run(&[
        "project",
        "extract",
        &archive.to_string_lossy(),
        &extracted.to_string_lossy(),
    ]);
    assert!(output.status.success());
    assert!(extracted.join("structure.cif").exists());
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn trajectory_info_and_frame() {
    let directory = temp_dir("trajectory");
    let path = directory.join("frames.xyz");
    std::fs::write(
        &path,
        "2\nLattice=\"4 0 0 0 4 0 0 0 4\"\nC 0 0 0\nO 1 0 0\n\
         2\nLattice=\"4 0 0 0 4 0 0 0 4\" energy=-1.0\nC 0.1 0 0\nO 1.1 0 0\n",
    )
    .unwrap();
    let output = run(&["--json", "trajectory", &path.to_string_lossy()]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["frames"], 2);
    let output = run(&[
        "--json",
        "trajectory",
        &path.to_string_lossy(),
        "--frame",
        "1",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(
        value["structure"]["sites"].as_array().expect("sites").len(),
        2
    );
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn trajectory_reads_xdatcar() {
    let directory = temp_dir("xdatcar");
    let path = directory.join("XDATCAR");
    std::fs::write(
        &path,
        "Si C\n1.0\n4 0 0\n0 4 0\n0 0 4\nSi C\n1 1\n\
         Direct configuration= 1\n0 0 0\n0.5 0.5 0.5\n\
         Direct configuration= 2\n0.1 0 0\n0.6 0.5 0.5\n",
    )
    .unwrap();
    let output = run(&["--json", "trajectory", &path.to_string_lossy()]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["frames"], 2);
    assert_eq!(value["elements"], serde_json::json!(["Si", "C"]));
    let output = run(&[
        "--json",
        "trajectory",
        &path.to_string_lossy(),
        "--frame",
        "1",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(
        value["structure"]["sites"].as_array().expect("sites").len(),
        2
    );
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn trajectory_reads_lammps_dump() {
    let directory = temp_dir("lammps-dump");
    let path = directory.join("dump.lammpstrj");
    std::fs::write(
        &path,
        "ITEM: TIMESTEP\n0\nITEM: NUMBER OF ATOMS\n2\n\
         ITEM: BOX BOUNDS pp pp pp\n0 10\n0 10\n0 10\n\
         ITEM: ATOMS id type element x y z\n1 1 C 0 0 0\n2 1 C 1 0 0\n",
    )
    .unwrap();
    let output = run(&["--json", "trajectory", &path.to_string_lossy()]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["frames"], 1);
    assert_eq!(value["elements"], serde_json::json!(["C", "C"]));
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn script_applies_commands_with_undo_semantics() {
    let directory = temp_dir("script");
    let path = directory.join("script.json");
    let source = std::fs::read_to_string(corpus("simple/Si.cif")).unwrap();
    let payload = serde_json::json!({
        "structure": source,
        "commands": [
            {"type": "set_element", "site": 0, "element": "Ge"}
        ]
    });
    std::fs::write(&path, serde_json::to_string(&payload).unwrap()).unwrap();
    let output = run(&["--json", "script", &path.to_string_lossy()]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["structure"]["sites"][0]["element"], "Ge");
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn analysis_porosity_and_nets() {
    let output = run(&[
        "--json",
        "analysis",
        "porosity",
        &corpus("simple/Si.cif"),
        "--spacing",
        "0.5",
    ]);
    assert!(output.status.success());
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert!(value["cell_volume"].as_f64().expect("volume") > 0.0);
    assert!(value["surface_area"].as_f64().expect("area") >= 0.0);
    assert_eq!(
        value["pore_limiting_diameter"],
        value["pore_limiting_diameter_voxel"]
    );
    for field in ["di", "df", "dif"] {
        assert!(
            value[field].as_f64().is_some_and(f64::is_finite),
            "missing {field}"
        );
    }
    for field in [
        "mc_accessible_surface_area",
        "mc_asa_per_mass",
        "mc_accessible_volume",
        "mc_probe_occupiable_volume",
        "mc_pov_per_mass",
    ] {
        assert!(
            value[field].as_f64().is_some_and(f64::is_finite),
            "missing {field}"
        );
    }
    assert!(
        (0..=3).contains(
            &value["zeo_channel_dimension"]
                .as_u64()
                .expect("channel dimension")
        )
    );
    assert!(
        value["mc_probe_occupiable_volume"].as_f64().expect("POAV")
            >= value["mc_accessible_volume"].as_f64().expect("AV")
    );
}

#[test]
fn render_is_deterministic_and_matches_the_golden() {
    let directory = temp_dir("render");
    let first = directory.join("first.png");
    let second = directory.join("second.png");
    for path in [&first, &second] {
        let output = run(&[
            "render",
            &corpus("simple/NaCl.cif"),
            "--format",
            "png",
            "--width",
            "320",
            "--height",
            "240",
            "--out",
            &path.to_string_lossy(),
        ]);
        assert!(
            output.status.success(),
            "stderr: {}",
            String::from_utf8_lossy(&output.stderr)
        );
    }
    let first_bytes = std::fs::read(&first).expect("first render");
    assert_eq!(first_bytes, std::fs::read(&second).expect("second render"));
    let golden =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/reference/core/render/nacl.png");
    assert_eq!(first_bytes, std::fs::read(golden).expect("golden render"));
    std::fs::remove_dir_all(&directory).unwrap();
}

#[test]
fn analysis_nets_and_overlay_run() {
    let directory = temp_dir("nets");
    let cgd = directory.join("pcu.cgd");
    std::fs::write(
        &cgd,
        "CRYSTAL\nNAME pcu\nGROUP P1\nNODE A 6 0 0 0\nNODE B 6 0.5 0 0\n\
         EDGE 0 0 0 0.5 0 0\nEND\n",
    )
    .expect("CGD");
    let output = run(&["--json", "analysis", "nets", cgd.to_str().expect("utf8")]);
    assert!(output.status.success());
    let nets: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(nets["entries"].as_array().map(Vec::len), Some(1));
    assert_eq!(nets["entries"][0]["name"], "pcu");

    let output = run(&["--json", "analysis", "overlay", cgd.to_str().expect("utf8")]);
    assert!(output.status.success());
    let overlay: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(overlay["sites"].as_array().map(Vec::len), Some(2));
    let _ = std::fs::remove_dir_all(&directory);
}
