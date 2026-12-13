//! CLI machine-learning commands (Phase 21).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

const SI: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/simple/Si.cif"
);
const EXTXYZ: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/external/tmqm/REJFUL_tmQM.xyz"
);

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

#[test]
fn ml_descriptors_and_workflow_run() {
    let graph = json(run(&["--json", "ml", "graph", SI]));
    assert!(graph["elements"].as_array().is_some());
    let soap = json(run(&["--json", "ml", "soap", SI]));
    assert!(soap["rows"].as_array().is_some());
    let acsf = json(run(&["--json", "ml", "acsf", SI]));
    assert!(acsf["rows"].as_array().is_some());
    let mbtr = json(run(&["--json", "ml", "mbtr", SI]));
    assert!(mbtr["features"].as_array().is_some());
    let mof = json(run(&["--json", "ml", "mof-features", SI]));
    assert!(mof["racs"].as_array().is_some());
    let workflow = json(run(&["--json", "ml", "active-workflow"]));
    assert!(workflow["steps"].as_array().is_some());
}

#[test]
fn ml_dataset_roundtrip_runs() {
    let directory = std::env::temp_dir().join(format!("xtalforge-ml-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    std::fs::create_dir_all(&directory).expect("temp dir");
    let dataset = directory.join("dataset.jsonl");
    let imported = run(&[
        "ml",
        "import",
        EXTXYZ,
        "--format",
        "extxyz",
        "--out",
        dataset.to_str().expect("utf8"),
    ]);
    assert!(imported.status.success());
    assert!(dataset.exists());

    let split = directory.join("split.json");
    let output = run(&[
        "ml",
        "split",
        dataset.to_str().expect("utf8"),
        "--out",
        split.to_str().expect("utf8"),
    ]);
    assert!(output.status.success());
    let split: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&split).expect("split")).expect("split JSON");
    assert_eq!(split["labels"].as_array().map(Vec::len), Some(1));

    let parquet = directory.join("dataset.parquet");
    let output = run(&[
        "ml",
        "parquet-write",
        dataset.to_str().expect("utf8"),
        "--out",
        parquet.to_str().expect("utf8"),
    ]);
    assert!(output.status.success());
    assert!(parquet.exists());

    let roundtrip = directory.join("roundtrip.jsonl");
    let output = run(&[
        "ml",
        "parquet-read",
        parquet.to_str().expect("utf8"),
        "--out",
        roundtrip.to_str().expect("utf8"),
    ]);
    assert!(output.status.success());
    assert!(roundtrip.exists());
    let _ = std::fs::remove_dir_all(&directory);
}
