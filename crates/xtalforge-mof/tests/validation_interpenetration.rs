//! Interpenetrated framework validation against recorded catenation cases
//! (Task 24.8.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_io::read_cif;
use xtalforge_mof::interpenetrate;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn twofold_interpenetration_matches_recorded_frameworks() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/rcsr_cgd.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("sites_exact").unwrap();
    let mut mismatches = 0usize;
    let mut compared = 0usize;
    for case in reference
        .cases
        .iter()
        .filter(|case| case["kind"] == "mof_interpenetrate")
    {
        let name = case["name"].as_str().unwrap();
        let folds = case["folds"].as_u64().unwrap() as u32;
        let expected = case["expected_sites"].as_u64().unwrap() as usize;
        let text =
            std::fs::read_to_string(repository.join(case["file"].as_str().unwrap())).unwrap();
        let structure = read_cif(&text).unwrap();
        assert!(interpenetrate(&structure, 1).is_err(), "{name}: one fold");
        assert!(interpenetrate(&structure, 0).is_err(), "{name}: zero folds");
        let doubled = interpenetrate(&structure, folds).unwrap();
        if doubled.sites().len() != expected {
            mismatches += 1;
        }
        assert_eq!(doubled.sites().len(), expected, "{name}: site count");
        assert_eq!(doubled.lattice().matrix(), structure.lattice().matrix());
        assert!(doubled.is_p1(), "{name}: interpenetration result is P1");
        assert!(
            doubled
                .sites()
                .iter()
                .all(|site| site.frac().iter().all(|value| (0.0..1.0).contains(value))),
            "{name}: fractional coordinates wrapped"
        );
        let original = structure.as_p1().unwrap();
        let sites = doubled.sites();
        let count = original.sites().len();
        assert_eq!(sites.len(), count * folds as usize);
        for (index, source) in original.sites().iter().enumerate() {
            let first = &sites[index];
            assert_eq!(
                first.element(),
                source.element(),
                "{name}: first copy element"
            );
            for axis in 0..3 {
                let delta = (first.frac()[axis] - source.frac()[axis] + 0.5).rem_euclid(1.0) - 0.5;
                assert!(delta.abs() < 1e-12, "{name}: first copy position");
                let copy_frac = (source.frac()[axis] + 0.5).rem_euclid(1.0);
                let shifted = sites[count + index].frac()[axis];
                let delta = (shifted - copy_frac + 0.5).rem_euclid(1.0) - 0.5;
                assert!(delta.abs() < 1e-12, "{name}: shifted copy position");
            }
        }
        assert_eq!(doubled, interpenetrate(&structure, folds).unwrap());
        compared += 1;
    }
    assert!(compared >= 2);
    let recorded = record(Measurement::new(
        "mof_interpenetrate",
        "MOF-5 and ZIF-8 twofold catenation cases",
        "L1",
        "recorded MOF-5 and ZIF-8 catenation cell counts",
        "site count mismatches",
        mismatches as f64,
        tolerance,
    ));
    assert!(recorded.passed);
}
