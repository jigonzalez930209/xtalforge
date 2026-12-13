//! CLI agent verb script (Phase 8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

const NACL: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/simple/NaCl.cif"
);

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

#[test]
fn agent_script_runs_load_and_info() {
    let text = std::fs::read_to_string(NACL).expect("NaCl");
    let script = serde_json::json!([
        {"verb": "load", "arguments": {"text": text, "format": "cif", "name": "nacl"}},
        {"verb": "info", "arguments": {}}
    ]);
    let directory = std::env::temp_dir().join(format!("xtalforge-agent-{}", std::process::id()));
    std::fs::create_dir_all(&directory).expect("temp dir");
    let path = directory.join("script.json");
    std::fs::write(&path, script.to_string()).expect("script");
    let output = run(&["--json", "agent", path.to_str().expect("utf8")]);
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let answers: serde_json::Value = serde_json::from_slice(&output.stdout).expect("JSON");
    assert_eq!(answers[0]["kind"], "loaded");
    assert_eq!(answers[1]["kind"], "info");
    assert_eq!(answers[1]["document"], "nacl");
    let _ = std::fs::remove_dir_all(&directory);
}
