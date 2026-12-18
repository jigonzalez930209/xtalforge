//! Special quasirandom structure correlations against icet (Task 24.6.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{
    MulticomponentSqsOptions, SqsOptions, multicomponent_sqs, special_quasirandom,
};
use xtalforge_io::read_cif;
use xtalforge_testkit::ReferenceFile;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn supercell(case: &serde_json::Value) -> [u32; 3] {
    let values = case["supercell"].as_array().unwrap();
    [
        values[0].as_u64().unwrap() as u32,
        values[1].as_u64().unwrap() as u32,
        values[2].as_u64().unwrap() as u32,
    ]
}

fn floats(case: &serde_json::Value, key: &str) -> Vec<f64> {
    case[key]
        .as_array()
        .unwrap()
        .iter()
        .map(|value| value.as_f64().unwrap())
        .collect()
}

#[test]
fn sqs_correlations_and_objectives_match_icet() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/sqs_icet.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let correlation_tolerance = reference.tolerance("correlation_absolute").unwrap();
    let objective_tolerance = reference.tolerance("objective_absolute").unwrap();

    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let structure = read_cif(case["cif"].as_str().unwrap()).unwrap();
        let cell = supercell(case);
        let seed = case["seed"].as_u64().unwrap();
        let cutoff = case["cutoff"].as_f64().unwrap();
        let iterations = case["iterations"].as_u64().unwrap() as usize;
        match case["kind"].as_str().unwrap() {
            "binary" => {
                let result = special_quasirandom(
                    &structure,
                    &SqsOptions {
                        supercell: cell,
                        seed,
                        cutoff,
                        iterations,
                        ..SqsOptions::default()
                    },
                )
                .unwrap();
                let reported: Vec<f64> = result
                    .shells
                    .iter()
                    .map(|shell| shell.correlation)
                    .collect();
                let expected = floats(case, "xtalforge_pair_correlations");
                let icet_pair = floats(case, "icet_pair_correlations");
                assert_eq!(reported.len(), expected.len(), "{name}: pair shells");
                assert_eq!(icet_pair.len(), expected.len(), "{name}: icet pair shells");
                for (index, (actual, target)) in reported.iter().zip(&icet_pair).enumerate() {
                    let error = (actual - target).abs();
                    assert!(
                        error <= correlation_tolerance,
                        "{name}: pair {index} {actual} vs icet {target}"
                    );
                    assert!(
                        (actual - expected[index]).abs() <= correlation_tolerance,
                        "{name}: pair {index} drifted from fixture"
                    );
                }
                let icet_triplet = floats(case, "icet_triplet_correlations");
                assert_eq!(icet_triplet.len(), 1, "{name}: icet triplet");
                assert!(
                    (result.triplet_correlation - icet_triplet[0]).abs() <= correlation_tolerance,
                    "{name}: triplet {} vs icet {}",
                    result.triplet_correlation,
                    icet_triplet[0]
                );
                let fixture_objective = case["xtalforge_objective"].as_f64().unwrap();
                assert!(
                    (result.objective - fixture_objective).abs() <= objective_tolerance,
                    "{name}: objective drifted from fixture"
                );
                let icet_objective = case["icet_objective"].as_f64().unwrap();
                assert!(
                    result.objective <= icet_objective + objective_tolerance,
                    "{name}: objective {} worse than icet {icet_objective}",
                    result.objective
                );
            }
            "multicomponent" => {
                let result = multicomponent_sqs(
                    &structure,
                    &MulticomponentSqsOptions {
                        supercell: cell,
                        seed,
                        cutoff,
                        iterations,
                        max_order: case["max_order"].as_u64().unwrap() as usize,
                        ..MulticomponentSqsOptions::default()
                    },
                )
                .unwrap();
                let vector = floats(case, "icet_cluster_vector");
                for (index, value) in vector.iter().enumerate().skip(1) {
                    assert!(
                        value.abs() <= correlation_tolerance,
                        "{name}: icet cluster vector component {index} is {value}"
                    );
                }
                let expected_pair = floats(case, "xtalforge_pair_correlations");
                assert_eq!(result.pair_shells.len(), expected_pair.len());
                for (shell, expected) in result.pair_shells.iter().zip(&expected_pair) {
                    assert!(
                        (shell.correlation - expected).abs() <= correlation_tolerance,
                        "{name}: pair shell {} drifted",
                        shell.correlation
                    );
                    assert!(shell.correlation.abs() <= correlation_tolerance);
                }
                let expected_triplet = floats(case, "xtalforge_triplet_correlations");
                assert_eq!(result.triplet_shells.len(), expected_triplet.len());
                for (shell, expected) in result.triplet_shells.iter().zip(&expected_triplet) {
                    assert!(
                        (shell.correlation - expected).abs() <= correlation_tolerance,
                        "{name}: triplet shell {} drifted",
                        shell.correlation
                    );
                    assert!(shell.correlation.abs() <= correlation_tolerance);
                }
                let icet_objective = case["icet_objective"].as_f64().unwrap();
                let fixture_objective = case["xtalforge_objective"].as_f64().unwrap();
                assert!(
                    (result.objective - fixture_objective).abs() <= objective_tolerance,
                    "{name}: objective drifted from fixture"
                );
                assert!(
                    result.objective <= icet_objective + objective_tolerance,
                    "{name}: objective {} worse than icet {icet_objective}",
                    result.objective
                );
            }
            other => panic!("unknown SQS case kind {other}"),
        }
    }
}
