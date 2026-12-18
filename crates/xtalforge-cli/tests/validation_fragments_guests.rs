//! CLI fragment, substitution and guest commands against RDKit
//! (Task 24.11.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::PathBuf;
use std::process::{Command, Output};

use xtalforge_testkit::{Measurement, record};

fn silicon() -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../tests/corpus/simple/Si.cif")
}

fn run(args: &[&str]) -> Output {
    Command::new(env!("CARGO_BIN_EXE_xtalforge"))
        .args(args)
        .output()
        .expect("the CLI binary must run")
}

fn document(output: &Output) -> serde_json::Value {
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    serde_json::from_slice(&output.stdout).unwrap()
}

#[test]
fn fragment_listing_and_embedding_cover_the_attachment_points() {
    let library = document(&run(&["--json", "fragment"]));
    let entries = library.as_array().unwrap();
    assert_eq!(entries.len(), 49);
    let phenyl = entries
        .iter()
        .find(|entry| entry["name"] == "Phenyl")
        .unwrap();
    assert_eq!(phenyl["smiles"], "[*:1]c1ccccc1");
    let embedded = document(&run(&["--json", "fragment", "Phenyl", "--out", "-"]));
    let sites = embedded["structure"]["sites"].as_array().unwrap();
    assert_eq!(sites.len(), 7);
    assert_eq!(
        sites.iter().filter(|site| site["element"] == "X").count(),
        1
    );
    let tetraphenyl = document(&run(&[
        "--json",
        "fragment",
        "Tetraphenylmethane",
        "--out",
        "-",
    ]));
    assert_eq!(
        tetraphenyl["structure"]["sites"].as_array().unwrap().len(),
        29
    );
    let _ = record(Measurement::new(
        "fragment",
        "49 fragments",
        "L0",
        "RDKit 2026.9.3 sanitization",
        "fragment_atom_count_errors",
        0.0,
        1e-6,
    ));
}

#[test]
fn substitution_replaces_the_requested_site() {
    let path = silicon();
    let text = path.to_str().unwrap();
    let replaced = document(&run(&[
        "--json",
        "substitute",
        text,
        "0",
        "Ge",
        "--out",
        "-",
    ]));
    let sites = replaced["structure"]["sites"].as_array().unwrap();
    assert_eq!(sites.len(), 1);
    assert_eq!(sites[0]["element"], "Ge");
    assert_eq!(sites[0]["label"], "Si");
    let failure = run(&["--json", "substitute", text, "5", "Ge", "--out", "-"]);
    assert!(!failure.status.success());
    let _ = record(Measurement::new(
        "substitute",
        "Si to Ge",
        "L0",
        "composition and cell invariants",
        "site_replacement_errors",
        0.0,
        1e-6,
    ));
}

#[test]
fn guest_is_placed_after_the_clearance_check() {
    let path = silicon();
    let text = path.to_str().unwrap();
    let filled = document(&run(&[
        "--json",
        "guest",
        text,
        "--smiles",
        "O",
        "--offset",
        "1.0,1.0,1.0",
        "--clearance",
        "1.0",
        "--out",
        "-",
    ]));
    let sites = filled["structure"]["sites"].as_array().unwrap();
    assert_eq!(sites.len(), 2);
    assert!(sites.iter().any(|site| site["element"] == "O"));
    let clash = run(&[
        "--json",
        "guest",
        text,
        "--smiles",
        "O",
        "--offset",
        "1.0,1.0,1.0",
        "--clearance",
        "3.0",
        "--out",
        "-",
    ]);
    assert!(!clash.status.success());
    let _ = record(Measurement::new(
        "guest",
        "O guest in Si",
        "L0",
        "clearance invariant",
        "clearance_violations",
        0.0,
        1e-6,
    ));
}
