//! Structure matching, grouping, periodic RMSD and Kabsch (Task 24.4.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::{kabsch_alignment, periodic_rmsd};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{MatcherOptions, SpeciesComparator, group_structures, match_structures};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn options() -> MatcherOptions {
    MatcherOptions {
        ltol: 0.2,
        stol: 0.3,
        angle_tol: 5.0,
        comparator: SpeciesComparator::Exact,
        allow_supercell: true,
    }
}

fn read(repository: &Path, relative: &str) -> xtalforge_core::Structure {
    let text = std::fs::read_to_string(repository.join(relative)).unwrap();
    read_cif(&text).unwrap()
}

#[test]
fn matcher_pairs_groups_and_geometry_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/matcher.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let case = &reference.cases[0];
    let pairs = case["pairs"].as_array().unwrap();
    assert!(pairs.len() >= 90, "expected the full variant catalogue");
    let mut pair_failures = 0;
    let mut pair_messages = Vec::new();
    let mut worst_rms = 0.0_f64;
    for pair in pairs {
        let first = read(&repository, pair["first"].as_str().unwrap());
        let second = read(&repository, pair["second"].as_str().unwrap());
        let outcome = match_structures(&first, &second, &options()).unwrap();
        let expected = pair["matched"].as_bool().unwrap();
        if outcome.matched != expected {
            pair_failures += 1;
            pair_messages.push(format!(
                "{} vs {}: matched {} expected {expected}",
                pair["first"].as_str().unwrap(),
                pair["second"].as_str().unwrap(),
                outcome.matched
            ));
            continue;
        }
        if expected {
            let reference_rms = pair["rms"].as_f64().unwrap();
            let tolerance = pair["rms_tolerance"].as_f64().unwrap_or(1e-6);
            let error = if pair["kind"].as_str().unwrap().starts_with("rattled") {
                (outcome.rms - reference_rms).max(0.0)
            } else {
                (outcome.rms - reference_rms).abs()
            };
            worst_rms = worst_rms.max(error);
            if error > tolerance {
                pair_failures += 1;
                pair_messages.push(format!(
                    "{} vs {}: rms {} expected {}",
                    pair["first"].as_str().unwrap(),
                    pair["second"].as_str().unwrap(),
                    outcome.rms,
                    reference_rms
                ));
            }
        }
    }
    let group_files = case["group_files"].as_array().unwrap();
    let structures = group_files
        .iter()
        .map(|file| read(&repository, file.as_str().unwrap()))
        .collect::<Vec<_>>();
    let groups = group_structures(&structures, &options()).unwrap();
    let mut actual_groups = groups
        .into_iter()
        .map(|mut group| {
            group.sort_unstable();
            group
        })
        .collect::<Vec<_>>();
    actual_groups.sort_by_key(|group| group.first().copied().unwrap_or(usize::MAX));
    let mut expected_groups = case["groups"]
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
    expected_groups.sort_by_key(|group| group.first().copied().unwrap_or(usize::MAX));
    assert_eq!(actual_groups, expected_groups);
    let mut worst_kabsch = 0.0_f64;
    for kabsch_case in case["kabsch"].as_array().unwrap() {
        let points = kabsch_case["points"]
            .as_array()
            .unwrap()
            .iter()
            .map(|point| {
                let point = point.as_array().unwrap();
                [
                    point[0].as_f64().unwrap(),
                    point[1].as_f64().unwrap(),
                    point[2].as_f64().unwrap(),
                ]
            })
            .collect::<Vec<_>>();
        let reference_points = kabsch_case["reference"]
            .as_array()
            .unwrap()
            .iter()
            .map(|point| {
                let point = point.as_array().unwrap();
                [
                    point[0].as_f64().unwrap(),
                    point[1].as_f64().unwrap(),
                    point[2].as_f64().unwrap(),
                ]
            })
            .collect::<Vec<_>>();
        let alignment = kabsch_alignment(&points, &reference_points).unwrap();
        worst_kabsch =
            worst_kabsch.max((alignment.rmsd - kabsch_case["rms"].as_f64().unwrap()).abs());
        let expected_aligned = kabsch_case["aligned"].as_array().unwrap();
        for (actual, expected) in alignment.aligned.iter().zip(expected_aligned) {
            let expected = expected.as_array().unwrap();
            for (index, value) in actual.iter().enumerate() {
                let expected = expected[index].as_f64().unwrap();
                worst_kabsch = worst_kabsch.max((value - expected).abs());
            }
        }
        let expected_translation = kabsch_case["translation"].as_array().unwrap();
        for (actual, expected) in alignment.translation.iter().zip(expected_translation) {
            worst_kabsch = worst_kabsch.max((actual - expected.as_f64().unwrap()).abs());
        }
    }
    let mut worst_rdkit = 0.0_f64;
    for rdkit_case in case["rdkit"].as_array().unwrap() {
        let points = rdkit_case["points"]
            .as_array()
            .unwrap()
            .iter()
            .map(|point| {
                let point = point.as_array().unwrap();
                [
                    point[0].as_f64().unwrap(),
                    point[1].as_f64().unwrap(),
                    point[2].as_f64().unwrap(),
                ]
            })
            .collect::<Vec<_>>();
        let reference_points = rdkit_case["reference"]
            .as_array()
            .unwrap()
            .iter()
            .map(|point| {
                let point = point.as_array().unwrap();
                [
                    point[0].as_f64().unwrap(),
                    point[1].as_f64().unwrap(),
                    point[2].as_f64().unwrap(),
                ]
            })
            .collect::<Vec<_>>();
        let alignment = kabsch_alignment(&points, &reference_points).unwrap();
        let expected_aligned = rdkit_case["aligned"].as_array().unwrap();
        for (actual, expected) in alignment.aligned.iter().zip(expected_aligned) {
            let expected = expected.as_array().unwrap();
            for (index, value) in actual.iter().enumerate() {
                worst_rdkit = worst_rdkit.max((value - expected[index].as_f64().unwrap()).abs());
            }
        }
    }
    let mut worst_periodic = 0.0_f64;
    for periodic_case in case["periodic"].as_array().unwrap() {
        let first = read(&repository, periodic_case["first"].as_str().unwrap());
        let second = read(&repository, periodic_case["second"].as_str().unwrap());
        let mapping = periodic_case["mapping"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_u64().unwrap() as usize)
            .collect::<Vec<_>>();
        let rms = periodic_rmsd(&first, &second, &mapping).unwrap();
        worst_periodic = worst_periodic.max((rms - periodic_case["rms"].as_f64().unwrap()).abs());
    }
    let _ = record(Measurement::new(
        "match_structures",
        "12 materials and variants",
        "L2",
        "pymatgen 2026.10.24",
        "confusion_matrix_differences",
        pair_failures as f64,
        0.5,
    ));
    let _ = record(Measurement::new(
        "match_structures",
        "matched pairs",
        "L2",
        "pymatgen 2026.10.24",
        "max_rms_error_A",
        worst_rms,
        1e-4,
    ));
    let _ = record(Measurement::new(
        "kabsch_alignment",
        "random point sets",
        "L2",
        "scipy 1.18.1",
        "max_coordinate_error_A",
        worst_kabsch,
        1e-10,
    ));
    let _ = record(Measurement::new(
        "kabsch_alignment",
        "RDKit molecules",
        "L2",
        "RDKit 2026.9.3",
        "max_coordinate_error_A",
        worst_rdkit,
        1e-10,
    ));
    let _ = record(Measurement::new(
        "periodic_rmsd",
        "origin-shift and rattled pairs",
        "L2",
        "pymatgen 2026.10.24",
        "max_rms_error_A",
        worst_periodic,
        1e-6,
    ));
    assert_eq!(pair_failures, 0, "{}", pair_messages.join("\n"));
    assert!(worst_rms <= 1e-4, "worst matcher RMS error {worst_rms}");
    assert!(worst_kabsch <= 1e-10, "worst Kabsch error {worst_kabsch}");
    assert!(worst_rdkit <= 1e-10, "worst RDKit error {worst_rdkit}");
    assert!(
        worst_periodic <= 1e-6,
        "worst periodic RMSD error {worst_periodic}"
    );
}
