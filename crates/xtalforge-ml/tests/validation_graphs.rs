//! Crystal graphs against pymatgen (Task 24.13.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::Lattice;
use xtalforge_io::read_cif;
use xtalforge_ml::{GraphOptions, crystal_graph};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn crystal_graph_edges_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/graphs.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("distance_A").unwrap();
    let mut failures = Vec::new();
    let mut compared = 0usize;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let graph = crystal_graph(
            &structure,
            &GraphOptions {
                cutoff: case["cutoff"].as_f64().unwrap(),
                max_neighbors: None,
            },
        )
        .unwrap();
        let lattice = Lattice::new(graph.lattice).unwrap();
        let find = |element: &str, frac: [f64; 3]| {
            graph
                .positions
                .iter()
                .enumerate()
                .filter(|(index, _)| graph.elements[*index] == element)
                .min_by(|(_, left), (_, right)| {
                    lattice
                        .distance(**left, frac)
                        .total_cmp(&lattice.distance(**right, frac))
                })
                .map(|(index, _)| index)
        };
        let edges = graph
            .edge_from
            .iter()
            .enumerate()
            .map(|(index, from)| {
                (
                    *from,
                    graph.edge_to[index],
                    graph.edge_image[index],
                    graph.distances[index],
                )
            })
            .collect::<Vec<_>>();
        let expected = case["edges"].as_array().unwrap();
        for edge in expected {
            let from = edge["from"].as_array().unwrap();
            let to = edge["to"].as_array().unwrap();
            let from_frac = [
                from[1][0].as_f64().unwrap(),
                from[1][1].as_f64().unwrap(),
                from[1][2].as_f64().unwrap(),
            ];
            let to_frac = [
                to[1][0].as_f64().unwrap(),
                to[1][1].as_f64().unwrap(),
                to[1][2].as_f64().unwrap(),
            ];
            let Some(source) = find(from[0].as_str().unwrap(), from_frac) else {
                failures.push(format!("{file}: no source {from:?}"));
                continue;
            };
            let Some(target) = find(to[0].as_str().unwrap(), to_frac) else {
                failures.push(format!("{file}: no target {to:?}"));
                continue;
            };
            let image = [
                edge["image"][0].as_i64().unwrap() as i32,
                edge["image"][1].as_i64().unwrap() as i32,
                edge["image"][2].as_i64().unwrap() as i32,
            ];
            let distance = edge["distance"].as_f64().unwrap();
            let matched = edges.iter().any(|(a, b, offset, value)| {
                ((*a == source && *b == target && *offset == image)
                    || (*a == target && *b == source && *offset == image.map(|x| -x)))
                    && (value - distance).abs() <= tolerance
            });
            if !matched {
                failures.push(format!(
                    "{file}: missing edge {source}->{target} {image:?} {distance}"
                ));
            }
        }
        if graph.num_edges() != case["n_edges"].as_u64().unwrap() as usize {
            failures.push(format!(
                "{file}: {} edges vs {}",
                graph.num_edges(),
                case["n_edges"]
            ));
        }
        compared += 1;
    }
    let _ = record(Measurement::new(
        "crystal_graph",
        "five catalogue materials including non-cubic cells",
        "L2",
        "pymatgen 2026.10.24 get_all_neighbors",
        "mismatched_cases",
        failures.len() as f64,
        tolerance,
    ));
    assert!(
        failures.is_empty(),
        "{} graph differences:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(compared >= 5);
}

#[test]
fn graph_campaign_fixture_covers_the_catalogue_and_core_subset() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/graphs_campaign.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("distance_A").unwrap();
    assert_eq!(reference.cases.len(), 90);
    let mut ok = 0usize;
    let mut failed_reads = 0usize;
    for case in &reference.cases {
        match case["status"].as_str().unwrap() {
            "read_failed" => failed_reads += 1,
            "ok" => {
                ok += 1;
                assert_eq!(case["cutoff"].as_f64().unwrap(), 4.5);
                assert_eq!(case["pymatgen_missing"].as_u64().unwrap(), 0);
                assert_eq!(case["pymatgen_extra"].as_u64().unwrap(), 0);
                assert_eq!(case["ase_missing"].as_u64().unwrap(), 0);
                assert_eq!(case["ase_extra"].as_u64().unwrap(), 0);
                assert!(case["max_distance_error"].as_f64().unwrap() <= tolerance);
                assert_eq!(case["edge_set_sha256"].as_str().unwrap().len(), 64);
                let zero = case["zero_distance_edges"].as_u64().unwrap();
                assert_eq!(
                    case["edges"].as_u64().unwrap() - zero,
                    case["pymatgen_edges"].as_u64().unwrap()
                );
                assert_eq!(
                    case["edges"].as_u64().unwrap(),
                    case["ase_edges"].as_u64().unwrap()
                );
            }
            other => panic!("unexpected campaign status {other}"),
        }
    }
    assert_eq!(ok, 89);
    assert_eq!(failed_reads, 1);
}
