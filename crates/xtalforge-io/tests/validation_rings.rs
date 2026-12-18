//! Rings against RDKit SSSR and IZA channel sizes (Task 24.2.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};
use xtalforge_core::{ring_paths, rings};
use xtalforge_io::{read_cif, read_xyz};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn molecule_rings_match_rdkit_and_paths_are_consistent() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/rings.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let file = case["file"].as_str().unwrap();
        if case["kind"].as_str() != Some("molecule") {
            continue;
        }
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_xyz(&text).unwrap();
        let found = rings(&structure, 20).unwrap();
        let ours: BTreeSet<Vec<usize>> = found.iter().map(|ring| ring.atoms.clone()).collect();
        let expected: BTreeSet<Vec<usize>> = case["rings"]
            .as_array()
            .unwrap()
            .iter()
            .map(|ring| {
                ring.as_array()
                    .unwrap()
                    .iter()
                    .map(|atom| atom.as_u64().unwrap() as usize)
                    .collect()
            })
            .collect();
        let difference = ours.symmetric_difference(&expected).count();
        worst = worst.max(difference as f64);
        let _ = record(Measurement::new(
            "rings",
            name,
            "L2",
            "RDKit 2026.9.3 SSSR",
            "ring_atom_set_differences",
            difference as f64,
            0.5,
        ));
        if difference != 0 {
            failures.push(format!("{name}: {difference} ring atom sets differ"));
        }
        let paths = ring_paths(&structure, 20).unwrap();
        if paths.len() != found.len() {
            failures.push(format!(
                "{name}: {} paths vs {} rings",
                paths.len(),
                found.len()
            ));
        }
        for path in paths {
            let mut atoms: Vec<usize> = path.iter().map(|step| step.atom).collect();
            atoms.sort_unstable();
            atoms.dedup();
            if !ours.contains(&atoms) {
                failures.push(format!("{name}: ring path has no matching ring"));
            }
        }
    }
    assert!(worst <= 0.5, "worst ring atom-set difference {worst}");
    assert!(
        failures.is_empty(),
        "{} ring checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}

#[test]
fn zeolite_rings_include_the_iza_channel_size() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/rings.json")).unwrap();
    let mut failures = Vec::new();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let file = case["file"].as_str().unwrap();
        if case["kind"].as_str() != Some("zeolite") {
            continue;
        }
        let channel = case["channel_size"].as_u64().unwrap() as usize;
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let found = rings(&structure, 12).unwrap();
        let sizes: BTreeSet<usize> = found.iter().map(|ring| ring.size()).collect();
        let present = sizes.contains(&channel);
        worst = worst.max(if present { 0.0 } else { 1.0 });
        let _ = record(Measurement::new(
            "rings",
            name,
            "L3",
            "IZA Structure Commission",
            "channel_size_present",
            if present { 0.0 } else { 1.0 },
            0.5,
        ));
        if !present {
            failures.push(format!(
                "{name}: IZA {channel}-ring missing, sizes {sizes:?}"
            ));
        }
    }
    assert!(worst <= 0.5, "missing IZA channel ring");
    assert!(
        failures.is_empty(),
        "{} zeolite checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
}
