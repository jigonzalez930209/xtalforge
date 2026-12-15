//! CLI generation and prototype commands (Phase 20).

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
const CU: &str = concat!(
    env!("CARGO_MANIFEST_DIR"),
    "/../../tests/corpus/simple/Cu.cif"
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
fn generation_commands_run() {
    let prototypes = json(run(&["--json", "generate", "prototypes"]));
    assert!(
        prototypes
            .as_array()
            .is_some_and(|items| items.iter().any(|item| item["label"] == "B1"))
    );
    let b1 = json(run(&["--json", "generate", "prototype", "B1"]));
    assert_eq!(b1["structure"]["sites"].as_array().map(Vec::len), Some(2));
    let identified = json(run(&["--json", "generate", "identify", NACL]));
    assert_eq!(identified["label"], "B1");

    let layer = json(run(&[
        "--json",
        "generate",
        "layer",
        "--composition",
        "C:1,N:1",
        "--layer-group",
        "1",
        "--seed",
        "7",
    ]));
    assert!(layer["structure"]["sites"].as_array().is_some());
    let rod = json(run(&[
        "--json",
        "generate",
        "rod",
        "--composition",
        "Si:1",
        "--rod-group",
        "1",
    ]));
    assert!(rod["structure"]["sites"].as_array().is_some());
    let rod_groups = json(run(&["--json", "generate", "rod-groups"]));
    assert_eq!(rod_groups.as_array().map(Vec::len), Some(14));

    let crystal = json(run(&[
        "--json",
        "generate",
        "crystal",
        "--composition",
        "Na:4,Cl:4",
        "--space-group",
        "225",
        "--seed",
        "7",
    ]));
    assert_eq!(crystal["space_group"], 225);
    let range = json(run(&[
        "--json",
        "generate",
        "crystal-range",
        "--groups",
        "225,227",
        "--composition",
        "Na:4,Cl:4",
        "--seed",
        "5",
    ]));
    assert_eq!(range.as_array().map(Vec::len), Some(2));

    let functionalized = json(run(&[
        "--json",
        "generate",
        "functionalize",
        CU,
        "--groups",
        "amino,fluorine",
        "--fractions",
        "0.0,1.0",
        "--seed",
        "7",
        "--no-descriptors",
    ]));
    assert_eq!(functionalized["records"].as_array().map(Vec::len), Some(4));
}

#[test]
fn search_and_evolution_commands_run() {
    let search = json(run(&[
        "--json",
        "generate",
        "search",
        "--composition",
        "Na:4,Cl:4",
        "--space-groups",
        "225",
        "--structures",
        "2",
        "--seed",
        "3",
    ]));
    assert_eq!(search["generated"], 2);
    assert_eq!(search["relaxed"], 2);
    assert_eq!(search["duplicates_removed"], 1);
    assert_eq!(search["calculator"], "uff");
    assert_eq!(search["seed"], 3);
    assert_eq!(search["hits"].as_array().map(Vec::len), Some(1));
    assert_eq!(search["hits"][0]["space_group"], 225);
    let evolve = json(run(&[
        "--json",
        "generate",
        "evolve",
        "--composition",
        "Na:4,Cl:4",
        "--space-groups",
        "225",
        "--population",
        "2",
        "--generations",
        "1",
        "--seed",
        "3",
    ]));
    assert_eq!(evolve["generations"].as_array().map(Vec::len), Some(2));
    assert_eq!(evolve["relaxations"], 3);
    assert_eq!(evolve["calculator"], "uff");
    assert_eq!(evolve["seed"], 3);
    assert_eq!(evolve["hits"].as_array().map(Vec::len), Some(2));
    assert_eq!(evolve["hits"][0]["space_group"], 225);
}

#[test]
fn mof_dataset_command_runs() {
    let dataset = json(run(&[
        "--json",
        "generate",
        "mof-dataset",
        "--topologies",
        "pcu",
        "--nodes",
        "Zn4O",
        "--linkers",
        "benzene",
        "--limit",
        "1",
        "--no-relax",
        "--no-descriptors",
    ]));
    assert_eq!(dataset["records"].as_array().map(Vec::len), Some(1));
    assert_eq!(dataset["built"], 1);
}

#[test]
fn generate_molecule_command_runs() {
    let directory = std::env::temp_dir().join(format!("xtalforge-molecule-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    std::fs::create_dir_all(&directory).expect("temp dir");
    let molecule = directory.join("methane.xyz");
    std::fs::write(
        &molecule,
        "5\nmethane\nC 0 0 0\nH 0.629 0.629 0.629\nH -0.629 -0.629 0.629\n\
         H -0.629 0.629 -0.629\nH 0.629 -0.629 -0.629\n",
    )
    .expect("molecule");
    let result = json(run(&[
        "--json",
        "generate",
        "molecule",
        "--molecule",
        molecule.to_str().expect("utf8"),
        "--space-group",
        "1",
        "--copies",
        "1",
        "--seed",
        "7",
    ]));
    assert_eq!(
        result["structure"]["sites"].as_array().map(Vec::len),
        Some(5)
    );
    let _ = std::fs::remove_dir_all(&directory);
}
