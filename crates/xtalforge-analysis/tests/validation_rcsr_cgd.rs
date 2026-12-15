//! RCSR CGD expansion, IZA codes and catenation classes (Task 24.8.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::{BTreeMap, BTreeSet};
use std::io::Read;
use std::path::{Path, PathBuf};

use flate2::read::GzDecoder;
use xtalforge_analysis::contraction::{ContractionOptions, NetNodeRule, contract};
use xtalforge_analysis::{NetEdge, QuotientGraph, RcsrIndex};
use xtalforge_core::{BondRules, SymOp, perceive_bonds};
use xtalforge_io::cgd::{CgdEntry, read_cgd};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{LayerGroup, SpaceGroup};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn gzip_text(path: &Path) -> String {
    let mut text = String::new();
    GzDecoder::new(std::fs::File::open(path).unwrap())
        .read_to_string(&mut text)
        .unwrap();
    text
}

fn layer_number(group: &str) -> Option<u32> {
    match group.to_ascii_lowercase().as_str() {
        "p1" => Some(1),
        "p2" => Some(3),
        "pm" => Some(11),
        "pg" => Some(12),
        "cm" => Some(13),
        "p2mm" | "pmm" => Some(23),
        "p2mg" | "pmg" => Some(24),
        "p2gg" | "pgg" => Some(25),
        "c2mm" | "cmm" => Some(26),
        "p4" => Some(49),
        "p4mm" => Some(55),
        "p4gm" | "p4g" => Some(56),
        "p3" => Some(65),
        "p3m1" => Some(69),
        "p31m" => Some(70),
        "p6" => Some(73),
        "p6mm" | "p6m" => Some(77),
        _ => None,
    }
}

fn expand_with(
    entry: &CgdEntry,
    dim: usize,
    operations: &[SymOp],
    tolerance: f64,
) -> Result<QuotientGraph, String> {
    let periodic = |a: f64, b: f64| ((a - b + 0.5).rem_euclid(1.0) - 0.5).abs();
    let wrap = |point: [f64; 3]| {
        [
            point[0].rem_euclid(1.0),
            point[1].rem_euclid(1.0),
            if dim == 2 {
                0.0
            } else {
                point[2].rem_euclid(1.0)
            },
        ]
    };
    let mut nodes: Vec<[f64; 3]> = Vec::new();
    let find_or_add = |point: [f64; 3], nodes: &mut Vec<[f64; 3]>| -> usize {
        let point = wrap(point);
        for (index, node) in nodes.iter().enumerate() {
            if (0..dim).all(|axis| periodic(point[axis], node[axis]) < tolerance) {
                return index;
            }
        }
        nodes.push(point);
        nodes.len() - 1
    };
    for node in &entry.nodes {
        let mut point = [0.0; 3];
        let length = node.frac.len().min(3);
        point[..length].copy_from_slice(&node.frac[..length]);
        for operation in operations {
            let image = operation.apply(point);
            find_or_add(image, &mut nodes);
        }
    }
    let find_node = |point: [f64; 3], nodes: &[[f64; 3]]| -> Result<usize, String> {
        let wrapped = wrap(point);
        nodes
            .iter()
            .position(|node| (0..dim).all(|axis| periodic(wrapped[axis], node[axis]) < tolerance))
            .ok_or_else(|| format!("{}: no node matches {:?}", entry.name, point))
    };
    let mut edges = BTreeSet::new();
    for (first, second) in &entry.edges {
        let mut first_point = [0.0; 3];
        let mut second_point = [0.0; 3];
        let first_length = first.len().min(3);
        first_point[..first_length].copy_from_slice(&first[..first_length]);
        let second_length = second.len().min(3);
        second_point[..second_length].copy_from_slice(&second[..second_length]);
        for operation in operations {
            let images = [operation.apply(first_point), operation.apply(second_point)];
            let indices = [find_node(images[0], &nodes)?, find_node(images[1], &nodes)?];
            let mut shifts = [[0i32; 3]; 2];
            for slot in 0..2 {
                let index = indices[slot];
                for axis in 0..dim {
                    let value = (images[slot][axis] - nodes[index][axis]).round();
                    if (images[slot][axis] - nodes[index][axis] - value).abs() > tolerance {
                        return Err(format!("{}: lattice shift does not close", entry.name));
                    }
                    shifts[slot][axis] = value as i32;
                }
            }
            let shift = [
                shifts[1][0] - shifts[0][0],
                shifts[1][1] - shifts[0][1],
                shifts[1][2] - shifts[0][2],
            ];
            let forward = NetEdge {
                a: indices[0],
                b: indices[1],
                shift,
            };
            let reverse = NetEdge {
                a: indices[1],
                b: indices[0],
                shift: shift.map(|value| -value),
            };
            edges.insert(forward.min(reverse));
        }
    }
    Ok(QuotientGraph {
        nodes,
        edges: edges.into_iter().collect(),
        labels: (0..entry.nodes.len())
            .map(|index| format!("N{index}"))
            .collect(),
    })
}

fn expand_entry(entry: &CgdEntry, tolerance: f64) -> Result<QuotientGraph, String> {
    let dim = if entry.nodes.first().is_some_and(|node| node.frac.len() == 2)
        || entry.cell.as_ref().is_some_and(|cell| cell.len() == 3)
    {
        2
    } else {
        3
    };
    if dim == 2 {
        let number = layer_number(&entry.group)
            .ok_or_else(|| format!("{}: unknown plane group {}", entry.name, entry.group))?;
        let operations = LayerGroup::from_number(number)
            .map_err(|error| error.to_string())?
            .operations;
        return expand_with(entry, dim, &operations, tolerance);
    }
    let base = match entry.group.as_str() {
        "Cmca" => "Cmce",
        "Cmma" => "Cmme",
        "Ccca:2" => "Ccce:2",
        other => other,
    };
    let mut candidates = vec![base.to_owned()];
    if !base.contains(':') {
        candidates.push(format!("{base}:2"));
    }
    let mut last_error = format!("{}: no usable group {}", entry.name, entry.group);
    for symbol in candidates {
        let Ok(group) = SpaceGroup::parse(&symbol) else {
            continue;
        };
        match expand_with(entry, dim, &group.operations, tolerance) {
            Ok(graph) => return Ok(graph),
            Err(error) => last_error = error,
        }
    }
    Err(last_error)
}

fn keyed_names(repository: &Path) -> BTreeSet<String> {
    let text = gzip_text(&repository.join("data/rcsr/rcsr-2019-06-01.json.gz"));
    let rows: serde_json::Value = serde_json::from_str(&text).unwrap();
    rows["nets"]
        .as_array()
        .unwrap()
        .iter()
        .filter(|row| {
            row.get(7)
                .and_then(serde_json::Value::as_str)
                .is_some_and(|key| !key.is_empty())
        })
        .map(|row| row[0].as_str().unwrap().to_owned())
        .collect()
}

fn t_net_graph(structure: &xtalforge_core::Structure) -> QuotientGraph {
    let p1 = structure.as_p1().unwrap();
    let sites = p1.sites();
    let bonds = perceive_bonds(&p1, BondRules::default()).unwrap();
    let mut adjacency: Vec<Vec<(usize, [i32; 3])>> = vec![Vec::new(); sites.len()];
    for bond in &bonds.bonds {
        adjacency[bond.i].push((bond.j, bond.image));
        adjacency[bond.j].push((bond.i, bond.image.map(|value| -value)));
    }
    let t_atoms: Vec<usize> = sites
        .iter()
        .enumerate()
        .filter(|(_, site)| matches!(site.element(), "Si" | "Al"))
        .map(|(index, _)| index)
        .collect();
    let position: BTreeMap<usize, usize> = t_atoms
        .iter()
        .enumerate()
        .map(|(position, atom)| (*atom, position))
        .collect();
    let nodes: Vec<[f64; 3]> = t_atoms.iter().map(|atom| sites[*atom].frac()).collect();
    let mut edges = BTreeSet::new();
    for (oxygen, site) in sites.iter().enumerate() {
        if site.element() != "O" {
            continue;
        }
        let neighbours: Vec<(usize, [i32; 3])> = adjacency[oxygen]
            .iter()
            .copied()
            .filter(|(atom, _)| position.contains_key(atom))
            .collect();
        assert_eq!(
            neighbours.len(),
            2,
            "oxygen {oxygen} must bridge two T atoms"
        );
        let (first, first_shift) = neighbours[0];
        let (second, second_shift) = neighbours[1];
        let shift = [
            second_shift[0] - first_shift[0],
            second_shift[1] - first_shift[1],
            second_shift[2] - first_shift[2],
        ];
        let forward = NetEdge {
            a: position[&first],
            b: position[&second],
            shift,
        };
        let reverse = NetEdge {
            a: position[&second],
            b: position[&first],
            shift: shift.map(|value| -value),
        };
        edges.insert(forward.min(reverse));
    }
    QuotientGraph {
        nodes,
        edges: edges.into_iter().collect(),
        labels: t_atoms
            .iter()
            .map(|atom| sites[*atom].element().to_owned())
            .collect(),
    }
}

#[test]
fn all_keyed_rcsr_nets_identify_from_their_cgd_data() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/rcsr_cgd.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let case = reference
        .cases
        .iter()
        .find(|case| case["kind"] == "rcsr_cgd")
        .unwrap();
    let keyed = keyed_names(&repository);
    let text = gzip_text(&repository.join("data/rcsr/RCSRnets-2019-06-01.cgd.gz"));
    let file = read_cgd(&text);
    let index = RcsrIndex::from_embedded().unwrap();
    let entries: Vec<&CgdEntry> = file
        .entries
        .iter()
        .filter(|entry| keyed.contains(&entry.name))
        .collect();
    #[derive(Default)]
    struct Tally {
        expanded: usize,
        failures: usize,
        ambiguous: usize,
        nodes: usize,
        edges: usize,
        messages: Vec<String>,
    }
    let workers = std::thread::available_parallelism()
        .map(std::num::NonZeroUsize::get)
        .unwrap_or(1)
        .clamp(1, 8);
    let chunk_size = entries.len().div_ceil(workers).max(1);
    let tallies: Vec<Tally> = std::thread::scope(|scope| {
        let handles: Vec<_> = entries
            .chunks(chunk_size)
            .map(|chunk| {
                let index = &index;
                scope.spawn(move || {
                    let mut tally = Tally::default();
                    for entry in chunk {
                        match expand_entry(entry, 1e-3) {
                            Ok(graph) => {
                                tally.expanded += 1;
                                tally.nodes += graph.nodes.len();
                                tally.edges += graph.edges.len();
                                let found = index.identify(&graph).unwrap();
                                if found.names.len() > 1 {
                                    tally.ambiguous += 1;
                                }
                                if !found.names.iter().any(|name| name == &entry.name) {
                                    tally.failures += 1;
                                    tally.messages.push(format!(
                                        "{}: {:?} ({})",
                                        entry.name,
                                        found.names,
                                        found.verdict()
                                    ));
                                }
                            }
                            Err(message) => {
                                tally.failures += 1;
                                tally.messages.push(message);
                            }
                        }
                    }
                    tally
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|handle| handle.join().unwrap())
            .collect()
    });
    let tally = tallies
        .into_iter()
        .fold(Tally::default(), |mut total, part| {
            total.expanded += part.expanded;
            total.failures += part.failures;
            total.ambiguous += part.ambiguous;
            total.nodes += part.nodes;
            total.edges += part.edges;
            total.messages.extend(part.messages);
            total
        });
    let mut failure_messages = tally.messages;
    failure_messages.sort();
    assert_eq!(
        tally.expanded,
        case["expanded_keyed"].as_u64().unwrap() as usize
    );
    assert_eq!(tally.expanded, keyed.len());
    assert_eq!(tally.failures, 0, "{failure_messages:?}");
    assert_eq!(
        tally.ambiguous,
        case["ambiguous_keyed"].as_u64().unwrap() as usize
    );
    assert_eq!(tally.nodes, case["total_nodes"].as_u64().unwrap() as usize);
    assert_eq!(tally.edges, case["total_edges"].as_u64().unwrap() as usize);
    let tolerance = reference.tolerance("identification_exact").unwrap();
    let recorded = record(Measurement::new(
        "net_invariants",
        "2,909 keyed RCSR nets expanded from the bundled CGD snapshot",
        "L2",
        "RCSR 2019-06-01 CGD and catalogue",
        "self-identification failures",
        tally.failures as f64,
        tolerance,
    ));
    assert!(recorded.passed);
}

#[test]
fn iza_zeolites_give_their_rcsr_names_and_contract() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/rcsr_cgd.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let index = RcsrIndex::from_embedded().unwrap();
    let tolerance = reference.tolerance("identification_exact").unwrap();
    let mut mismatches = 0usize;
    let mut contracted = 0usize;
    for case in reference.cases.iter().filter(|case| case["kind"] == "iza") {
        let name = case["name"].as_str().unwrap();
        let text =
            std::fs::read_to_string(repository.join(case["file"].as_str().unwrap())).unwrap();
        let structure = read_cif(&text).unwrap();
        let graph = t_net_graph(&structure);
        let found = index.identify(&graph).unwrap();
        let expected: Vec<&str> = case["expected_rcsr"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_str().unwrap())
            .collect();
        let matches = if expected.is_empty() {
            found.names.is_empty() && found.verdict() == "unknown"
        } else {
            expected
                .iter()
                .all(|wanted| found.names.iter().any(|candidate| candidate == wanted))
        };
        if !matches {
            mismatches += 1;
        }
        assert!(
            matches,
            "{name}: found {:?}, expected {expected:?}",
            found.names
        );
        if expected.is_empty() {
            assert!(!found.nearest.is_empty(), "{name}: no nearest candidates");
        }
        if name != "SOD" {
            let options = ContractionOptions {
                rule: NetNodeRule::Atoms,
                contract_degree_two: true,
                tolerance: 0.05,
            };
            let net = contract(&structure, &options).unwrap();
            let contracted_found = net.identify().unwrap();
            if expected.is_empty() {
                assert!(
                    contracted_found.names.is_empty(),
                    "{name}: contraction found {:?}",
                    contracted_found.names
                );
            } else {
                assert!(
                    contracted_found
                        .names
                        .iter()
                        .any(|candidate| expected.contains(&candidate.as_str())),
                    "{name}: contraction found {:?}",
                    contracted_found.names
                );
            }
            contracted += 1;
        }
    }
    assert!(contracted >= 2);
    let recorded = record(Measurement::new(
        "net_contraction",
        "LTA, FAU, SOD and MFI simplified zeolite frameworks",
        "L3",
        "IZA framework codes and RCSR 2019-06-01",
        "IZA identification mismatches",
        mismatches as f64,
        tolerance,
    ));
    assert!(recorded.passed);
}
