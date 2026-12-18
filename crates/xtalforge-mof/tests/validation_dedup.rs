//! Deduplication classes against pymatgen on the CoRE MOF subset (Task 24.8.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Lattice, Structure, StructureBuilder};
use xtalforge_io::read_cif;
use xtalforge_mof::deduplicate;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn shifted(structure: &Structure, shift: [f64; 3]) -> Structure {
    let mut builder =
        StructureBuilder::new(structure.name(), *structure.lattice()).hall(structure.hall());
    for operation in structure.operations() {
        builder = builder.operation(*operation);
    }
    for site in structure.sites() {
        let frac = [
            site.frac()[0] + shift[0],
            site.frac()[1] + shift[1],
            site.frac()[2] + shift[2],
        ];
        builder = builder.site(site.clone().with_frac(Lattice::wrap(frac)).unwrap());
    }
    for bond in structure.explicit_bonds() {
        builder = builder.explicit_bond(*bond);
    }
    for bond in structure.topology_bonds() {
        builder = builder.topology_bond(*bond);
    }
    for (key, value) in structure.metadata() {
        builder = builder.metadata(key.clone(), value.clone());
    }
    builder.build().unwrap()
}

fn canonical(mut groups: Vec<Vec<usize>>) -> Vec<Vec<usize>> {
    for group in &mut groups {
        group.sort_unstable();
    }
    groups.sort();
    groups
}

#[test]
fn deduplication_partition_matches_pymatgen_on_core_mof() {
    let repository = root();
    let reference = ReferenceFile::load(repository.join("tests/reference/mof/dedup.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("groups_exact").unwrap();
    let mut failures = 0.0_f64;
    let mut compared = 0usize;
    for case in &reference.cases {
        let mut structures = Vec::new();
        for file in case["files"].as_array().unwrap() {
            let text = std::fs::read_to_string(repository.join(file.as_str().unwrap())).unwrap();
            structures.push(read_cif(&text).unwrap());
        }
        let base = structures.clone();
        for duplicate in case["duplicates"].as_array().unwrap() {
            let index = duplicate["index"].as_u64().unwrap() as usize;
            let shift = [
                duplicate["shift"][0].as_f64().unwrap(),
                duplicate["shift"][1].as_f64().unwrap(),
                duplicate["shift"][2].as_f64().unwrap(),
            ];
            structures.push(shifted(&base[index], shift));
        }
        let expected = case["groups"]
            .as_array()
            .unwrap()
            .iter()
            .map(|group| {
                group
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|value| value.as_u64().unwrap() as usize)
                    .collect::<Vec<_>>()
            })
            .collect::<Vec<_>>();
        let actual = canonical(deduplicate(&structures).unwrap());
        let expected = canonical(expected);
        if actual != expected {
            failures += 1.0;
        }
        assert_eq!(
            actual, expected,
            "{}: deduplication partition differs from pymatgen",
            case["name"]
        );
        assert!(
            actual.iter().any(|group| group.len() > 1),
            "the fixture must exercise non-trivial grouping"
        );
        assert_eq!(actual.iter().map(Vec::len).sum::<usize>(), structures.len());
        compared += structures.len();
    }
    let _ = record(Measurement::new(
        "mof_deduplicate",
        format!("{compared} CoRE MOF subset structures"),
        "L2",
        "pymatgen 2026.10.24 StructureMatcher",
        "mismatched_partitions",
        failures,
        tolerance,
    ));
    assert!(compared >= 18);
}
