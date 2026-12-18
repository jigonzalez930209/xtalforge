//! The 1.15.0 deprecation set is frozen (Task 23.4.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::Path;

#[test]
fn the_deprecation_inventory_records_the_1_15_set() {
    let root = Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("docs").join("api").is_dir())
        .expect("repository root");
    let document: serde_json::Value = serde_json::from_str(
        &std::fs::read_to_string(root.join("docs/api/deprecations.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(document["schema_version"], 1);
    assert_eq!(document["since"], "1.15.0");
    assert_eq!(document["removal_version"], "2.0.0");
    let items = document["items"].as_array().unwrap();
    assert_eq!(items.len(), 6);
    let names = items
        .iter()
        .map(|item| item["old"].as_str().unwrap())
        .collect::<Vec<_>>();
    for expected in [
        "UffParams::x1",
        "UffParams::d1",
        "UffParams::z1",
        "interpolate_structures",
        "supercell_info",
        "--angle-tol (symmetry detect)",
    ] {
        assert!(names.contains(&expected), "missing deprecation {expected}");
    }
    for item in items {
        assert!(item["replacement"].as_str().unwrap().len() > 2);
        assert!(!item["mechanism"].as_str().unwrap().is_empty());
    }
}
