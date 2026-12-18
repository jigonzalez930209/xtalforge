//! `xtalforge provenance`: embedded record extraction (Task 24.13.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const RECORD: &str = r#"{"schema_version":1,"xtalforge_version":"1.14.2","operation":"pxrd","options":{"source":"Cu","wavelength":1.5406},"inputs":[{"name":"sample.cif","sha256":"60a0f78b507f6249a6e29eee34f3f2940188b0b995715a82a03469f5d1586275"}],"bundles":{"elements":"data-2026.11.13"},"seed":7,"timestamp":"2026-11-13T12:00:00Z"}"#;

const CIF: &str = "data_provenance
_cell_length_a 4
_cell_length_b 4
_cell_length_c 4
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_xtalforge_provenance
;__RECORD__
;
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0 0 0
";

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn temp_dir(tag: &str) -> PathBuf {
    let path =
        std::env::temp_dir().join(format!("xtalforge-cli-prov-{}-{tag}", std::process::id()));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).expect("temp dir");
    path
}

fn write(path: &Path, text: &str) -> String {
    std::fs::write(path, text).expect("write");
    path.to_string_lossy().into_owned()
}

#[test]
fn the_command_prints_the_exact_record() {
    let directory = temp_dir("record");
    let file = write(
        &directory.join("with-provenance.cif"),
        &CIF.replace("__RECORD__", RECORD),
    );
    let output = run(&["--json", "provenance", &file]);
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let value: serde_json::Value = serde_json::from_slice(&output.stdout).expect("record JSON");
    let expected: serde_json::Value = serde_json::from_str(RECORD).expect("expected JSON");
    assert_eq!(value, expected);
    let _ = std::fs::remove_dir_all(&directory);
}

#[test]
fn a_file_without_provenance_is_a_typed_error() {
    let directory = temp_dir("missing");
    let plain = CIF.replace("_xtalforge_provenance\n;__RECORD__\n;\n", "");
    let file = write(&directory.join("plain.cif"), &plain);
    let output = run(&["provenance", &file]);
    assert!(!output.status.success());
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(stderr.contains("no xtalforge provenance"), "{stderr}");
    let _ = std::fs::remove_dir_all(&directory);
}
