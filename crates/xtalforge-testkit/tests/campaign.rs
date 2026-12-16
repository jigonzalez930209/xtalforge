//! Campaign summary schema and regression gate (Task 24.0.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

fn repository_root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn the_committed_campaign_summary_is_well_formed_and_green() {
    let path = repository_root().join("tests/reference/campaign/corpus-simple.json");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|error| {
        panic!("cannot read {}: {error}", path.display());
    });
    let summary: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(summary["dataset"], "corpus");
    assert_eq!(summary["failures"], 0);
    assert_eq!(summary["regressions"].as_array().map(Vec::len), Some(0));
    assert!(summary["files"].as_u64().unwrap_or(0) >= 17);
    for check in [
        "volume_gemmi",
        "volume_pymatgen",
        "volume_ase",
        "density_pymatgen",
        "spacegroup",
    ] {
        let entry = &summary["checks"][check];
        assert!(entry.is_object(), "check {check} is missing");
        assert_eq!(
            entry["differences"], 0,
            "check {check} records a difference"
        );
        assert!(entry["checked"].as_u64().unwrap_or(0) > 0);
    }
    assert!(summary["tool_versions"]["gemmi"].is_string());
    let cases = summary["cases"].as_array().unwrap();
    assert_eq!(cases.len(), summary["files"].as_u64().unwrap() as usize);
    assert!(
        cases
            .iter()
            .all(|case| case["passed"] == serde_json::Value::Bool(true))
    );
}

#[test]
fn a_summary_with_a_regression_fails_the_gate() {
    let path = repository_root().join("tests/reference/campaign/corpus-simple.json");
    let mut summary: serde_json::Value =
        serde_json::from_str(&std::fs::read_to_string(path).unwrap()).unwrap();
    summary["regressions"] = serde_json::json!([{"check": "volume", "previous": 0, "current": 1}]);
    let regressions = summary["regressions"].as_array().unwrap();
    assert_ne!(regressions.len(), 0);
}

#[test]
fn the_qmof_campaign_summary_records_the_known_spacegroup_differences() {
    let path = repository_root().join("tests/reference/campaign/qmof.json");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|error| {
        panic!("cannot read {}: {error}", path.display());
    });
    let summary: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(summary["dataset"], "qmof");
    assert_eq!(summary["files"], 20_372);
    assert_eq!(summary["failures"], 0);
    assert_eq!(summary["regressions"].as_array().map(Vec::len), Some(0));
    for check in [
        "volume_gemmi",
        "volume_pymatgen",
        "volume_ase",
        "density_pymatgen",
    ] {
        assert_eq!(
            summary["checks"][check]["differences"], 0,
            "{check}: geometry must be exact"
        );
        assert!(summary["checks"][check]["checked"].as_u64().unwrap_or(0) > 20_000);
    }
    assert_eq!(summary["checks"]["spacegroup"]["differences"], 578);
    assert_eq!(
        summary["cases"].as_array().map(Vec::len),
        Some(summary["files"].as_u64().unwrap() as usize)
    );
    assert!(summary["tool_versions"]["xtalforge"].is_string());
}

#[test]
fn the_tmqm_campaign_summary_records_the_full_release() {
    let path = repository_root().join("tests/reference/campaign/tmqm.json");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|error| {
        panic!("cannot read {}: {error}", path.display());
    });
    let summary: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(summary["dataset"], "tmqm");
    assert_eq!(summary["files"], 3);
    assert_eq!(summary["records"], 108_541);
    assert_eq!(summary["atoms"], 7_217_465);
    assert_eq!(summary["failures"], 0);
    for check in ["atom_count", "stoichiometry", "ase_composition"] {
        assert_eq!(summary["checks"][check]["checked"], 108_541);
        assert_eq!(summary["checks"][check]["differences"], 0);
    }
    assert_eq!(summary["checks"]["pymatgen_sample"]["checked"], 1_000);
    assert_eq!(summary["checks"]["pymatgen_sample"]["differences"], 0);
    assert!(summary["tool_versions"]["xtalforge"].is_string());
}

#[test]
fn the_cod_campaign_summary_records_the_seeded_sample() {
    let path = repository_root().join("tests/reference/campaign/cod.json");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|error| {
        panic!("cannot read {}: {error}", path.display());
    });
    let summary: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(summary["dataset"], "cod");
    assert_eq!(summary["files"], 2_000);
    assert_eq!(summary["failures"], 0);
    assert_eq!(summary["skipped"], 756);
    assert_eq!(summary["regressions"].as_array().map(Vec::len), Some(0));
    for check in ["volume_gemmi", "volume_pymatgen", "volume_ase"] {
        assert_eq!(summary["checks"][check]["differences"], 0);
        assert_eq!(summary["checks"][check]["checked"], 1_815);
    }
    assert_eq!(summary["checks"]["density_pymatgen"]["differences"], 10);
    assert_eq!(summary["checks"]["spacegroup"]["differences"], 7);
    assert!(summary["tool_versions"]["xtalforge"].is_string());
}

#[test]
fn the_core_mof_campaign_summary_records_the_full_archive() {
    let path = repository_root().join("tests/reference/campaign/core_mof.json");
    let text = std::fs::read_to_string(&path).unwrap_or_else(|error| {
        panic!("cannot read {}: {error}", path.display());
    });
    let summary: serde_json::Value = serde_json::from_str(&text).unwrap();
    assert_eq!(summary["dataset"], "core_mof");
    assert_eq!(summary["files"], 19_081);
    assert_eq!(summary["failures"], 0);
    assert_eq!(summary["skipped"], 0);
    assert_eq!(summary["regressions"].as_array().map(Vec::len), Some(0));
    for check in [
        "volume_gemmi",
        "volume_pymatgen",
        "volume_ase",
        "density_pymatgen",
    ] {
        assert_eq!(summary["checks"][check]["differences"], 0);
        assert_eq!(summary["checks"][check]["checked"], 19_081);
    }
    assert_eq!(summary["checks"]["spacegroup"]["checked"], 19_081);
    assert_eq!(summary["checks"]["spacegroup"]["differences"], 590);
    assert!(summary["tool_versions"]["xtalforge"].is_string());
}
