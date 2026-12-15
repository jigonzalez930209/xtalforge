//! CLI coverage for the optional model cache (Task 24.14.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const PAYLOAD: &[u8] = b"mace model payload";
const PAYLOAD_SHA256: &str = "ff3aa26fcda3e4627b2e0a7fb4be875ea7c6e6d3919dedcba21db7ea0943dbb4";

fn scratch(name: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!(
        "xtalforge-cli-models-{}-{name}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&path);
    std::fs::create_dir_all(&path).expect("scratch directory");
    path
}

fn run(cache: &Path, args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .env("XTALFORGE_MODEL_CACHE", cache)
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

fn error_code(output: Output, expected: &str) {
    assert!(!output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stderr).expect("error JSON on stderr");
    assert_eq!(value["error"]["code"], expected, "{value}");
    assert_eq!(value["error"]["category"], "internal", "{value}");
}

#[test]
fn models_fetch_verify_and_remove_use_the_configured_cache() {
    let root = scratch("roundtrip");
    let cache = root.join("cache");
    let artifact = root.join("mace.model");
    std::fs::write(&artifact, PAYLOAD).expect("payload");

    let url = format!("file://{}", artifact.display());
    let fetched = json(run(
        &cache,
        &["--json", "models", "fetch", "mace-mp-0", "--url", &url],
    ));
    assert_eq!(fetched["name"], "mace-mp-0");
    assert_eq!(fetched["url"], url);
    assert_eq!(fetched["sha256"], PAYLOAD_SHA256);
    assert_eq!(fetched["bytes"], PAYLOAD.len() as u64);
    assert_eq!(fetched["license"], "MIT");
    assert!(
        fetched["fetched"]
            .as_u64()
            .is_some_and(|seconds| seconds > 1_700_000_000)
    );
    assert_eq!(
        std::fs::read(cache.join("mace-mp-0.model")).expect("cached artifact"),
        PAYLOAD
    );

    let verified = json(run(&cache, &["--json", "models", "verify", "mace-mp-0"]));
    assert_eq!(verified["name"], "mace-mp-0");
    assert_eq!(verified["sha256"], PAYLOAD_SHA256);
    assert_eq!(verified["ok"], true);

    let removed = json(run(&cache, &["--json", "models", "remove", "mace-mp-0"]));
    assert_eq!(removed["name"], "mace-mp-0");
    assert_eq!(removed["removed"], true);
    assert!(!cache.join("mace-mp-0.model").exists());
    assert!(!cache.join("mace-mp-0.json").exists());

    let removed_again = json(run(&cache, &["--json", "models", "remove", "mace-mp-0"]));
    assert_eq!(removed_again["removed"], false);

    let missing = run(&cache, &["--json", "models", "verify", "mace-mp-0"]);
    assert!(!missing.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&missing.stderr).expect("error JSON on stderr");
    assert_eq!(value["error"]["category"], "internal");
    assert!(
        value["error"]["message"]
            .as_str()
            .is_some_and(|text| text.contains("not cached")),
        "{value}"
    );
    let _ = std::fs::remove_dir_all(root);
}

#[test]
fn models_verify_detects_a_corrupted_artifact() {
    let root = scratch("corrupt");
    let cache = root.join("cache");
    let artifact = root.join("mace.model");
    std::fs::write(&artifact, PAYLOAD).expect("payload");
    let url = format!("file://{}", artifact.display());
    let _ = json(run(
        &cache,
        &["--json", "models", "fetch", "mace-mp-0", "--url", &url],
    ));
    std::fs::write(cache.join("mace-mp-0.model"), b"tampered").expect("tamper");
    let output = run(&cache, &["--json", "models", "verify", "mace-mp-0"]);
    error_code(output, "data");
    let _ = std::fs::remove_dir_all(root);
}
