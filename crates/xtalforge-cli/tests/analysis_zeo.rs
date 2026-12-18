//! CLI coverage for `analysis zeo` (Task 24.14.1).

#![cfg(unix)]
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const SILICON: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/simple/Si.cif"
);

const CHANNELS: &str = "\
Channels: 1
Pore Volume (A^3): 1234.5
Accessible volume (A^3): 1000.25
Surface Area (A^2): 2500.75
largest included sphere (A): 12.5
Largest Free Sphere (A): 9.25
Pore Limiting Diameter (A): 3.5
";

fn scratch(name: &str) -> PathBuf {
    let path =
        std::env::temp_dir().join(format!("xtalforge-cli-zeo-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).expect("scratch directory");
    path
}

fn fake_zeo(directory: &Path) {
    let path = directory.join("zeo++");
    let mut body = String::from(
        "#!/bin/sh\nif [ \"$1\" = \"-h\" ]; then\n  echo \"fake zeo++ 0.3\"\n  exit 0\nfi\n",
    );
    for line in CHANNELS.lines() {
        body.push_str(&format!("echo {line:?}\n"));
    }
    std::fs::write(&path, body).expect("zeo++ script");
    let mut permissions = std::fs::metadata(&path).expect("metadata").permissions();
    permissions.set_mode(0o755);
    std::fs::set_permissions(&path, permissions).expect("executable");
}

fn run(path: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .env("PATH", path)
        .output()
        .expect("the CLI binary must run")
}

#[test]
fn analysis_zeo_returns_the_parsed_channels() {
    let directory = scratch("channels");
    fake_zeo(&directory);
    let output = run(
        &directory,
        &[
            "--json",
            "analysis",
            "zeo",
            SILICON,
            "--probe",
            "1.2",
            "--samples",
            "100",
        ],
    );
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(value["pore_volume"], 1234.5);
    assert_eq!(value["accessible_volume"], 1000.25);
    assert_eq!(value["surface_area"], 2500.75);
    assert_eq!(value["largest_included_sphere"], 12.5);
    assert_eq!(value["largest_free_sphere"], 9.25);
    assert_eq!(value["pore_limiting_diameter"], 3.5);
    let _ = std::fs::remove_dir_all(directory);
}

#[test]
fn analysis_zeo_reports_missing_binary_and_bad_options() {
    let empty = scratch("missing");
    let output = run(&empty, &["--json", "analysis", "zeo", SILICON]);
    assert!(!output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stderr).expect("error JSON on stderr");
    assert_eq!(value["error"]["code"], "invalid_input");
    assert_eq!(value["error"]["category"], "input");
    assert!(
        value["error"]["message"]
            .as_str()
            .is_some_and(|text| text.contains("zeo++ is not available")),
        "{value}"
    );

    let directory = scratch("options");
    fake_zeo(&directory);
    let output = run(
        &directory,
        &["--json", "analysis", "zeo", SILICON, "--samples", "0"],
    );
    assert!(!output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stderr).expect("error JSON on stderr");
    assert_eq!(value["error"]["code"], "invalid_input");
    assert!(
        value["error"]["message"]
            .as_str()
            .is_some_and(|text| text.contains("sample count")),
        "{value}"
    );
    let _ = std::fs::remove_dir_all(empty);
    let _ = std::fs::remove_dir_all(directory);
}
