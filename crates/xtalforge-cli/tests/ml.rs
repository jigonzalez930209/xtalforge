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
const FE: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/simple/Fe.cif"
);
const EXTXYZ: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/external/tmqm/REJFUL_tmQM.xyz"
);
const ONNX: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../xtalforge-ml/data/onnx_linear.onnx"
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
    assert_eq!(graph["elements"].as_array().map(Vec::len), Some(8));
    assert_eq!(graph["distances"].as_array().map(Vec::len), Some(224));
    let soap = json(run(&["--json", "ml", "soap", SI]));
    assert_eq!(soap["rows"].as_array().map(Vec::len), Some(8));
    assert_eq!(soap["layout"].as_array().map(Vec::len), Some(50));
    let acsf = json(run(&["--json", "ml", "acsf", SI]));
    assert_eq!(acsf["rows"].as_array().map(Vec::len), Some(8));
    assert_eq!(acsf["names"].as_array().map(Vec::len), Some(5));
    let mbtr = json(run(&["--json", "ml", "mbtr", SI]));
    assert_eq!(mbtr["features"].as_array().map(Vec::len), Some(128));
    assert_eq!(mbtr["distance_grid"].as_array().map(Vec::len), Some(64));
    assert_eq!(mbtr["angle_grid"].as_array().map(Vec::len), Some(64));
    let mof = json(run(&["--json", "ml", "mof-features", SI]));
    assert_eq!(mof["racs"].as_array().map(Vec::len), Some(12));
    assert_eq!(mof["pore_vector"].as_array().map(Vec::len), Some(9));
    let workflow = json(run(&["--json", "ml", "active-workflow"]));
    assert_eq!(workflow["steps"].as_array().map(Vec::len), Some(6));
    assert_eq!(workflow["name"], "active-learning");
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

    let model = directory.join("model.json");
    let weights = vec![0.01_f64; 50];
    std::fs::write(
        &model,
        serde_json::json!({"name":"linear","weights":weights,"bias":0.0,"mean":[],"scale":[]})
            .to_string(),
    )
    .expect("model");
    let predicted = directory.join("predicted.jsonl");
    let output = run(&[
        "ml",
        "predict",
        dataset.to_str().expect("utf8"),
        "--model",
        model.to_str().expect("utf8"),
        "--features",
        "soap",
        "--out",
        predicted.to_str().expect("utf8"),
    ]);
    assert!(output.status.success());
    assert!(
        std::fs::read_to_string(&predicted)
            .expect("predicted")
            .contains("predicted")
    );

    let table = directory.join("features.json");
    std::fs::write(
        &table,
        r#"{"features":[[0,0,0],[1,0,0],[0,1,0],[0,0,1]],
            "uncertainties":[0.1,0.2,0.3,0.4]}"#,
    )
    .expect("table");
    let selected = json(run(&[
        "--json",
        "ml",
        "select",
        table.to_str().expect("utf8"),
        "--batch",
        "2",
    ]));
    assert_eq!(selected.as_array().map(Vec::len), Some(2));

    let _ = std::fs::remove_dir_all(&directory);
}

#[test]
fn onnx_predict_and_energy_run() {
    let prediction = json(run(&[
        "--json",
        "ml",
        "onnx-predict",
        ONNX,
        "--features",
        "[1,2,3,4,5,6]",
        "--n-features",
        "6",
    ]));
    assert_eq!(prediction, serde_json::json!([2.25]));
    let energy = json(run(&[
        "--json",
        "ml",
        "onnx-energy",
        FE,
        "--model",
        ONNX,
        "--n-features",
        "6",
    ]));
    assert!(energy["energy_ev"].as_f64().is_some_and(f64::is_finite));
}
