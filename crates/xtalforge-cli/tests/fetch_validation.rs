//! CLI remote fetchers served from recorded response caches (Task 24.12.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::hash_map::DefaultHasher;
use std::fs;
use std::hash::{Hash, Hasher};
use std::path::{Path, PathBuf};
use std::process::Command;

fn repository() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn cache_dir() -> PathBuf {
    std::env::temp_dir().join(format!("xtalforge-fetch-validation-{}", std::process::id()))
}

fn optimade_key(base: &str, filter: &str) -> String {
    let encoded: String = filter
        .bytes()
        .map(|byte| {
            if byte.is_ascii_alphanumeric() || matches!(byte, b'-' | b'_' | b'.' | b'~') {
                char::from(byte).to_string()
            } else {
                format!("%{byte:02X}")
            }
        })
        .collect();
    let url = format!(
        "{}/structures?page_limit=1&page_offset=0&filter={encoded}",
        base.trim_end_matches('/')
    );
    let mut hasher = DefaultHasher::new();
    url.hash(&mut hasher);
    format!("optimade-1-0-{:x}.json", hasher.finish())
}

fn run(cache: &Path, args: &[&str]) -> serde_json::Value {
    let output = Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .env("XTALFORGE_CACHE", cache)
        .output()
        .expect("CLI runs");
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).expect("stdout JSON")
}

#[test]
fn cached_fetchers_succeed_without_network() {
    let root = repository();
    let fixtures = root.join("crates/xtalforge/tests/fixtures/remote");
    let cache = cache_dir();
    let remote = cache.join("remote");
    fs::create_dir_all(&remote).unwrap();
    fs::copy(
        fixtures.join("cod-1000041.cif"),
        remote.join("cod-1000041.cif"),
    )
    .unwrap();
    fs::copy(
        fixtures.join("materials-project-mp-149.json"),
        remote.join("mp-149.json"),
    )
    .unwrap();
    let base = "http://recorded.invalid";
    fs::copy(
        fixtures.join("optimade-mp-149.json"),
        remote.join(optimade_key(base, "id=\"mp-149\"")),
    )
    .unwrap();

    let cod = run(&cache, &["--json", "fetch", "cod", "1000041"]);
    assert_eq!(cod["structure"]["sites"].as_array().map(Vec::len), Some(2));

    let mp = run(
        &cache,
        &["--json", "fetch", "mp", "mp-149", "--api-key", "test"],
    );
    assert_eq!(mp["structure"]["sites"].as_array().map(Vec::len), Some(2));

    let optimade = run(
        &cache,
        &[
            "--json",
            "fetch",
            "optimade",
            "--base",
            base,
            "--filter",
            "id=\"mp-149\"",
            "--limit",
            "1",
            "--offset",
            "0",
        ],
    );
    assert_eq!(optimade["count"], 1);
    assert_eq!(optimade["structures"][0]["id"], "mp-149");
    assert_eq!(
        optimade["structures"][0]["structure"]["structure"]["sites"]
            .as_array()
            .map(Vec::len),
        Some(2)
    );
    fs::remove_dir_all(&cache).unwrap();
}
