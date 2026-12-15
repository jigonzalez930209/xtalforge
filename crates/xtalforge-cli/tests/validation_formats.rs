//! CLI format registry, conversion and trajectory validation (Task 24.2.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn json(output: &Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).unwrap()
}

fn directory(name: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!(
        "xtalforge-cli-validation-formats-{name}-{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).unwrap();
    path
}

#[test]
fn registry_convert_and_formats_cover_every_writer() {
    let repository = root();
    let work = directory("convert");
    let source = repository.join("tests/corpus/simple/NaCl.cif");
    let entries = json(&run(&["--json", "formats"]));
    let entries = entries.as_array().unwrap();
    for (name, writable) in [
        ("cif", true),
        ("mcif", true),
        ("mmcif", false),
        ("poscar", true),
        ("pmg-json", true),
        ("cssr", true),
        ("gen", true),
        ("lammps-data", true),
        ("shelx", true),
        ("pdb", true),
        ("xyz", true),
        ("extxyz", true),
        ("sdf", true),
    ] {
        let entry = entries
            .iter()
            .find(|entry| entry["name"].as_str() == Some(name))
            .unwrap_or_else(|| panic!("missing registry entry {name}"));
        assert_eq!(entry["write"].as_bool(), Some(writable), "{name}");
        assert_eq!(entry["read"].as_bool(), Some(true), "{name}");
    }
    let p1 = work.join("p1.vasp");
    let converted = run(&[
        "convert",
        source.to_str().unwrap(),
        "--format",
        "poscar",
        "--out",
        p1.to_str().unwrap(),
    ]);
    assert!(
        converted.status.success(),
        "{}",
        String::from_utf8_lossy(&converted.stderr)
    );
    let mut verified = 0usize;
    for (format_name, extension) in [
        ("cif", "cif"),
        ("mcif", "mcif"),
        ("poscar", "vasp"),
        ("xyz", "xyz"),
        ("extxyz", "extxyz"),
        ("pmg-json", "json"),
        ("cssr", "cssr"),
        ("gen", "gen"),
        ("lammps", "data"),
        ("shelx", "res"),
        ("pdb", "pdb"),
        ("sdf", "sdf"),
    ] {
        let output = work.join(format!("out.{extension}"));
        let result = run(&[
            "convert",
            p1.to_str().unwrap(),
            "--format",
            format_name,
            "--out",
            output.to_str().unwrap(),
        ]);
        assert!(
            result.status.success(),
            "{format_name}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
        let summary = json(&run(&["--json", "info", output.to_str().unwrap()]));
        assert_eq!(
            summary["formula"].as_str(),
            Some("Na4 Cl4"),
            "{format_name}"
        );
        let _ = record(Measurement::new(
            "convert",
            format_name,
            "L2",
            "xtalforge CLI",
            "converted_structure",
            0.0,
            1e-9,
        ));
        verified += 1;
    }
    assert_eq!(verified, 12);
    let json_input = work.join("out.json");
    let back = run(&[
        "convert",
        json_input.to_str().unwrap(),
        "--format",
        "cif",
        "--out",
        work.join("back.cif").to_str().unwrap(),
    ]);
    assert!(
        back.status.success(),
        "{}",
        String::from_utf8_lossy(&back.stderr)
    );
    let text = std::fs::read_to_string(work.join("back.cif")).unwrap();
    assert!(text.contains("_atom_site_fract_x"));
    let _ = std::fs::remove_dir_all(&work);
}

#[test]
fn trajectory_and_xdatcar_round_trip_through_the_cli() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/formats.json")).unwrap();
    let work = directory("trajectory");
    for case in &reference.cases {
        let kind = case["kind"].as_str().unwrap();
        let (name, filename) = match kind {
            "xdatcar" => ("ASE XDATCAR", "ase.xdatcar"),
            "trajectory" => ("ASE extxyz trajectory", "ase.xyz"),
            _ => continue,
        };
        let path = work.join(filename);
        std::fs::write(&path, case["content"].as_str().unwrap()).unwrap();
        let info = json(&run(&["--json", "trajectory", path.to_str().unwrap()]));
        assert_eq!(info["frames"], 2, "{name}");
        assert_eq!(info["elements"].as_array().unwrap().len(), 8, "{name}");
        let frame = json(&run(&[
            "--json",
            "trajectory",
            path.to_str().unwrap(),
            "--frame",
            "1",
        ]));
        let sites = frame["structure"]["sites"].as_array().unwrap();
        assert_eq!(sites.len(), 8, "{name}");
        let lattice = frame["structure"]["lattice"].as_array().unwrap();
        assert!((lattice[0][0].as_f64().unwrap() - 5.62).abs() < 1e-5);
        let _ = record(Measurement::new(
            "trajectory",
            kind,
            "L2",
            "ASE 3.29.0",
            "trajectory_frames",
            0.0,
            1e-9,
        ));
    }
    let si = repository.join("tests/corpus/simple/Si.cif");
    let xdatcar = work.join("frames.xdatcar");
    let output = run(&[
        "features",
        "interpolate",
        si.to_str().unwrap(),
        si.to_str().unwrap(),
        "--images",
        "3",
        "--out",
        xdatcar.to_str().unwrap(),
    ]);
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = std::fs::read_to_string(&xdatcar).unwrap();
    assert_eq!(text.matches("Direct configuration=").count(), 3);
    assert!(!text.contains("Properties="));
    let info = json(&run(&["--json", "trajectory", xdatcar.to_str().unwrap()]));
    assert_eq!(info["frames"], 3);
    let _ = std::fs::remove_dir_all(&work);
}
