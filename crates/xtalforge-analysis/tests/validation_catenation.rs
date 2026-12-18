//! Blatov catenation classes for known translation, inversion and unrelated
//! net pairs (Task 24.8.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::interpenetration::{classify, classify_with_symmetry};
use xtalforge_analysis::{NetEdge, QuotientGraph};
use xtalforge_core::SymOp;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn pcu_twofold_translation() -> QuotientGraph {
    let pcu = QuotientGraph {
        nodes: vec![[0.0, 0.0, 0.0]],
        edges: vec![
            NetEdge {
                a: 0,
                b: 0,
                shift: [1, 0, 0],
            },
            NetEdge {
                a: 0,
                b: 0,
                shift: [0, 1, 0],
            },
            NetEdge {
                a: 0,
                b: 0,
                shift: [0, 0, 1],
            },
        ],
        labels: vec!["N".to_owned()],
    };
    let mut doubled = pcu.clone();
    doubled.nodes.push([0.5, 0.5, 0.5]);
    doubled.labels.push("N'".to_owned());
    for edge in &pcu.edges {
        doubled.edges.push(NetEdge {
            a: edge.a + 1,
            b: edge.b + 1,
            shift: edge.shift,
        });
    }
    doubled.edges.sort();
    doubled
}

fn inversion() -> SymOp {
    SymOp::new([[-1, 0, 0], [0, -1, 0], [0, 0, -1]], [0.0, 0.0, 0.0]).unwrap()
}

fn chain_pair(second_tail: [f64; 3]) -> QuotientGraph {
    let nodes = vec![
        [0.1, 0.0, 0.0],
        [0.2, 0.0, 0.0],
        [0.35, 0.0, 0.0],
        [0.9, 0.0, 0.0],
        [0.8, 0.0, 0.0],
        second_tail,
    ];
    let edges = vec![
        NetEdge {
            a: 0,
            b: 1,
            shift: [0, 0, 0],
        },
        NetEdge {
            a: 1,
            b: 2,
            shift: [0, 0, 0],
        },
        NetEdge {
            a: 0,
            b: 0,
            shift: [0, 0, 1],
        },
        NetEdge {
            a: 3,
            b: 4,
            shift: [0, 0, 0],
        },
        NetEdge {
            a: 4,
            b: 5,
            shift: [0, 0, 0],
        },
        NetEdge {
            a: 3,
            b: 3,
            shift: [0, 0, 1],
        },
    ];
    QuotientGraph {
        nodes,
        edges,
        labels: Vec::new(),
    }
}

#[test]
fn catenated_nets_follow_the_published_blatov_classes() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/rcsr_cgd.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let doubled = pcu_twofold_translation();
    let pair = chain_pair([0.65, 0.0, 0.0]);
    let unrelated = chain_pair([0.7, 0.0, 0.0]);
    let tolerance = reference.tolerance("class_exact").unwrap();
    let mut mismatches = 0usize;
    for case in reference
        .cases
        .iter()
        .filter(|case| case["kind"] == "catenation")
    {
        let name = case["name"].as_str().unwrap();
        let report = match name {
            "pcu-twofold-translation" => classify(&doubled).unwrap(),
            "inversion-pair" => classify_with_symmetry(&pair, &[inversion()], 1e-4).unwrap(),
            "unrelated-pair" => classify_with_symmetry(&unrelated, &[inversion()], 1e-4).unwrap(),
            other => panic!("unknown catenation case {other}"),
        };
        let expected_class = case["expected_class"].as_u64().unwrap() as u8;
        let expected_components = case["expected_components"].as_u64().unwrap() as usize;
        let expected_fold = case["expected_fold"].as_u64().unwrap() as usize;
        if report.class_number() != Some(expected_class)
            || report.components != expected_components
            || report.fold != expected_fold
        {
            mismatches += 1;
        }
        assert_eq!(
            report.class_number(),
            Some(expected_class),
            "{name}: {:?}",
            report.class
        );
        assert_eq!(report.components, expected_components, "{name}: components");
        assert_eq!(report.fold, expected_fold, "{name}: fold");
    }
    let recorded = record(Measurement::new(
        "interpenetration_classes",
        "pcu twofold translation and inversion/unrelated chain pairs",
        "L1",
        "Blatov et al., CrystEngComm 6 (2004) 377",
        "catenation class mismatches",
        mismatches as f64,
        tolerance,
    ));
    assert!(recorded.passed);
}
