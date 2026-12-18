//! Contract tests for the comparison helpers added by Task 24.0.3 and the
//! provenance loader of Task 24.0.2.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::PathBuf;
use xtalforge_testkit::graph::{Graph, compare_sets, isomorphic};
use xtalforge_testkit::pattern::{PatternPeak, compare_patterns};
use xtalforge_testkit::record::{Measurement, Recorder};
use xtalforge_testkit::reference::ReferenceFile;
use xtalforge_testkit::stats::{block_average, combined_z_score, z_score_summary};
use xtalforge_testkit::structure::{PeriodicAtom, PeriodicStructure, compare_structures};

fn cube() -> PeriodicStructure {
    PeriodicStructure::new(
        [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
        vec![
            PeriodicAtom::new("Na", [0.0, 0.0, 0.0]),
            PeriodicAtom::new("Cl", [0.5, 0.5, 0.5]),
        ],
    )
    .unwrap()
}

fn manifest(relative: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR")).join(relative)
}

#[test]
fn structure_comparison_accepts_translation_and_permutation() {
    let reference = cube();
    let shifted = PeriodicStructure::new(
        [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
        vec![
            PeriodicAtom::new("Cl", [1.25, 0.25, 0.75]),
            PeriodicAtom::new("Na", [0.75, 0.75, 0.25]),
        ],
    )
    .unwrap();
    let comparison = compare_structures(&reference, &shifted, &Default::default()).unwrap();
    assert!(comparison.max_displacement < 1e-12);
    assert!(comparison.translation.iter().all(|value| value.is_finite()));
}

#[test]
fn structure_comparison_rejects_a_different_cell_and_position() {
    let reference = cube();
    let stretched = PeriodicStructure::new(
        [[5.2, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
        vec![
            PeriodicAtom::new("Na", [0.0, 0.0, 0.0]),
            PeriodicAtom::new("Cl", [0.5, 0.5, 0.5]),
        ],
    )
    .unwrap();
    let error = compare_structures(&reference, &stretched, &Default::default()).unwrap_err();
    assert!(error.contains("metric tensor"), "{error}");

    let displaced = PeriodicStructure::new(
        [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
        vec![
            PeriodicAtom::new("Na", [0.0, 0.0, 0.0]),
            PeriodicAtom::new("Cl", [0.5, 0.5, 0.55]),
        ],
    )
    .unwrap();
    let error = compare_structures(&reference, &displaced, &Default::default()).unwrap_err();
    assert!(error.contains("positions differ"), "{error}");
}

#[test]
fn structure_construction_rejects_bad_input() {
    assert!(
        PeriodicStructure::new(
            [[0.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
            vec![PeriodicAtom::new("Na", [0.0, 0.0, 0.0])]
        )
        .is_err()
    );
    assert!(
        PeriodicStructure::new(
            [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]],
            vec![PeriodicAtom::new("Na", [f64::NAN, 0.0, 0.0])]
        )
        .is_err()
    );
}

#[test]
fn pattern_comparison_matches_and_reports_errors() {
    let reference = [
        PatternPeak::new(10.0, 100.0),
        PatternPeak::new(20.0, 50.0),
        PatternPeak::new(30.0, 25.0),
    ];
    let candidate = [
        PatternPeak::new(10.0001, 99.5),
        PatternPeak::new(20.0, 50.2),
        PatternPeak::new(30.0, 24.8),
    ];
    let comparison = compare_patterns(&reference, &candidate, 1e-3, 1e-6).unwrap();
    assert_eq!(comparison.matched, 3);
    assert!(comparison.unmatched.is_empty());
    assert!(comparison.extra.is_empty());
    assert!(comparison.rwp < 1e-2);
    assert!(comparison.pearson > 0.9999);
    assert!(comparison.worst_position_error <= 1e-3);

    let missing = compare_patterns(&reference, &candidate[..2], 1e-3, 1e-6).unwrap();
    assert_eq!(missing.matched, 2);
    assert_eq!(missing.unmatched, vec![30.0]);
    assert!(missing.rwp.is_finite());
}

#[test]
fn pattern_comparison_rejects_bad_input() {
    let empty: [PatternPeak; 0] = [];
    assert!(compare_patterns(&empty, &empty, 1.0, 1e-6).is_err());
    let peaks = [PatternPeak::new(1.0, 1.0)];
    assert!(compare_patterns(&peaks, &peaks, 0.0, 1e-6).is_err());
    assert!(compare_patterns(&peaks, &peaks, 1.0, 0.0).is_err());
}

#[test]
fn block_average_uses_the_block_means() {
    let samples = [1.0, 1.0, 1.0, 3.0, 3.0, 3.0, 5.0, 5.0, 5.0, 7.0, 7.0, 7.0];
    let average = block_average(&samples, 3).unwrap();
    assert_eq!(average.blocks, 4);
    assert!((average.mean - 4.0).abs() < 1e-12);
    // Block means 1, 3, 5, 7: Bessel-corrected standard deviation sqrt(20/3)
    // divided by sqrt(4).
    let expected = (20.0_f64 / 3.0).sqrt() / 2.0;
    assert!((average.standard_error - expected).abs() < 1e-12);
    assert!(block_average(&samples, 0).is_err());
    assert!(block_average(&samples, 100).is_err());
}

#[test]
fn z_scores_combine_errors_and_summarise_the_distribution() {
    assert!((combined_z_score(1.0, 1.0, 0.1, 0.1).unwrap() - 0.0).abs() < 1e-12);
    let z = combined_z_score(1.3, 1.0, 0.2, 0.2).unwrap();
    assert!((z - 1.060_660_171_779_821_2).abs() < 1e-12);
    assert!(combined_z_score(1.0, 1.0, -0.1, 0.0).is_err());
    let summary = z_score_summary(&[-1.0, 1.0, -1.0, 1.0]).unwrap();
    assert!((summary.mean - 0.0).abs() < 1e-12);
    assert!((summary.standard_deviation - 1.154_700_538).abs() < 1e-9);
    assert!(z_score_summary(&[1.0]).is_err());
}

#[test]
fn graph_isomorphism_handles_permutations_and_rejects_different_structures() {
    let mut first = Graph::new(4);
    first.add_edge(0, 1).unwrap();
    first.add_edge(1, 2).unwrap();
    first.add_edge(2, 3).unwrap();
    let mut second = Graph::new(4);
    second.add_edge(2, 3).unwrap();
    second.add_edge(3, 0).unwrap();
    second.add_edge(0, 1).unwrap();
    assert!(isomorphic(&first, &second));

    let mut star = Graph::new(4);
    star.add_edge(0, 1).unwrap();
    star.add_edge(0, 2).unwrap();
    star.add_edge(0, 3).unwrap();
    assert!(!isomorphic(&first, &star));
    assert!(first.add_edge(0, 9).is_err());
}

#[test]
fn set_comparison_lists_both_differences() {
    assert!(compare_sets(&[1, 2, 3], &[3, 2, 1]).is_ok());
    let error = compare_sets(&[1, 2, 3], &[2, 3, 4]).unwrap_err();
    assert!(error.contains("missing [1]"), "{error}");
    assert!(error.contains("extra [4]"), "{error}");
}

#[test]
fn reference_loader_verifies_its_input_digests() {
    let fixture = manifest("tests/fixtures/reference/example.json");
    let reference = ReferenceFile::load(&fixture).unwrap();
    assert_eq!(reference.created, "2026-12-10");
    assert_eq!(reference.tolerance("position_A").unwrap(), 1e-6);
    assert_eq!(
        reference.tool_versions.get("gemmi").map(String::as_str),
        Some("0.7.5")
    );
    let root = manifest("../..");
    reference.verify_inputs(&root).unwrap();
    assert!(reference.tolerance("missing").is_err());
    assert!(ReferenceFile::load(manifest("tests/fixtures/reference/missing.json")).is_err());
}

#[test]
fn reference_loader_tampered_digest_fails_loudly() {
    let text = std::fs::read_to_string(manifest("tests/fixtures/reference/example.json")).unwrap();
    let replaced = text.replace(
        "76b6fd95e06eab5a0016bafc251507195b5c1ff03b260f29f449c3af4aeb37fd",
        "0000000000000000000000000000000000000000000000000000000000000000",
    );
    let path = manifest("tests/fixtures/reference/tampered.json");
    std::fs::write(&path, replaced).unwrap();
    let reference = ReferenceFile::load(&path).unwrap();
    let error = reference.verify_inputs(manifest("../..")).unwrap_err();
    assert!(error.contains("digest mismatch"), "{error}");
    std::fs::remove_file(&path).unwrap();
}

#[test]
fn recorder_appends_json_lines() {
    let path = std::env::temp_dir().join(format!(
        "xtalforge-measurements-{}.jsonl",
        std::process::id()
    ));
    let _ = std::fs::remove_file(&path);
    let recorder = Recorder::new(&path);
    let first = Measurement::new(
        "pxrd",
        "Si",
        "L2",
        "pymatgen 2026.10.24",
        "max_2theta",
        1e-5,
        1e-4,
    );
    let second = Measurement::new(
        "pxrd",
        "Si",
        "L2",
        "pymatgen 2026.10.24",
        "max_2theta",
        2e-4,
        1e-4,
    );
    recorder.record(&first).unwrap();
    recorder.record(&second).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    assert_eq!(text.lines().count(), 2);
    assert!(text.contains("\"passed\":false"), "{text}");
    assert!((first.ratio - 0.1).abs() < 1e-12);
    assert!(!second.passed);
    std::fs::remove_file(&path).unwrap();
}
