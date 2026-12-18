//! CLI calculator selection for in-process GFN methods (Task 23.3.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::process::{Command, Output};

const WATER: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/materials/molecules/water.xyz"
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
fn ff_energy_selects_each_gfn_method() {
    for (engine, expected) in [
        ("gfn0", -118.825_828_784_287_5),
        ("gfn1", -156.967_068_728_123_76),
        ("gfn2", -137.967_382_580_373_62),
    ] {
        let value = json(run(&["--json", "ff", "energy", WATER, "--engine", engine]));
        assert_eq!(value["calculator"], engine);
        let energy = value["energy"].as_f64().expect("energy");
        assert!(
            (energy - expected).abs() <= 1e-9 * expected.abs(),
            "{engine}: {energy} != {expected}"
        );
    }
}

#[test]
fn gfn2_runs_forces_and_reports_unknown_engines() {
    let value = json(run(&[
        "--json",
        "ff",
        "optimize",
        WATER,
        "--engine",
        "gfn2",
        "--max-steps",
        "1",
        "--force-tolerance",
        "1000",
    ]));
    let energy = value["energy"].as_f64().expect("energy");
    assert!((energy + 137.967_382_580_373_62).abs() <= 1e-4);
    assert_eq!(value["steps"], 0);
    assert_eq!(value["converged"], true);

    let output = run(&["--json", "ff", "energy", WATER, "--engine", "nope"]);
    assert!(!output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stderr).expect("error JSON on stderr");
    assert_eq!(value["error"]["code"], "unknown_calculator");
    assert_eq!(value["error"]["category"], "input");
    assert!(
        value["error"]["message"]
            .as_str()
            .is_some_and(|text| text.contains("nope")),
        "{value}"
    );

    let output = run(&[
        "--json",
        "ff",
        "optimize",
        WATER,
        "--engine",
        "gfn0",
        "--max-steps",
        "1",
    ]);
    assert!(!output.status.success());
    let value: serde_json::Value =
        serde_json::from_slice(&output.stderr).expect("error JSON on stderr");
    assert!(
        value["error"]["message"]
            .as_str()
            .is_some_and(|text| text.contains("GFN2")),
        "{value}"
    );
}
