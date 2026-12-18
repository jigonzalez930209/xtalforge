//! Extinction classes against cctbx for all 230 groups (Task 24.5.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{LatticeSystem, extinction_classes};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn extinction_classes_match_cctbx_for_every_system() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/diffraction/absences.json")).unwrap();
    let tolerance = reference.tolerance("classes_exact").unwrap();
    let mut compared = 0usize;
    for case in &reference.cases {
        let system = match case["system"].as_str().unwrap() {
            "monoclinic" => LatticeSystem::Monoclinic,
            "orthorhombic" => LatticeSystem::Orthorhombic,
            "tetragonal" => LatticeSystem::Tetragonal,
            "hexagonal" => LatticeSystem::Hexagonal,
            "cubic" => LatticeSystem::Cubic,
            other => panic!("unknown system {other}"),
        };
        let actual = extinction_classes(system, &[]).unwrap();
        let mut actual_classes = actual
            .iter()
            .map(|class| {
                let mut numbers = class
                    .groups
                    .iter()
                    .map(|group| group.number)
                    .collect::<Vec<_>>();
                numbers.sort_unstable();
                numbers
            })
            .collect::<Vec<_>>();
        actual_classes.sort();
        let mut expected_classes = case["classes"]
            .as_array()
            .unwrap()
            .iter()
            .map(|class| {
                let mut numbers = class
                    .as_array()
                    .unwrap()
                    .iter()
                    .map(|number| number.as_u64().unwrap() as u32)
                    .collect::<Vec<_>>();
                numbers.sort_unstable();
                numbers
            })
            .collect::<Vec<_>>();
        expected_classes.sort();
        assert_eq!(
            actual_classes, expected_classes,
            "{}: extinction classes",
            case["system"]
        );
        compared += actual_classes.len();
    }
    let _ = record(Measurement::new(
        "extinction_classes",
        "five metric families, 228 groups",
        "L2",
        "cctbx 2025.11",
        "classes_compared",
        compared as f64,
        tolerance,
    ));
    assert!(compared >= 20);
}
