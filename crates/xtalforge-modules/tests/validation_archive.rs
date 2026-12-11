//! Deterministic in-memory workspace archives (Task 24.2.9).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_modules::{RunRecord, RunStatus, archive_records, read_archived_records};

fn record(id: &str, module: &str, created: u64) -> RunRecord {
    RunRecord {
        id: id.to_owned(),
        module: module.to_owned(),
        input: "Si.cif".to_owned(),
        status: RunStatus::Done,
        outputs: vec!["out.cif".to_owned()],
        data: serde_json::json!({"created": created}),
        created,
    }
}

#[test]
fn the_workspace_archive_is_byte_identical_and_sorted() {
    let records = vec![
        record("run-2", "pxrd", 2),
        record("run-1", "demo", 1),
        record("run-3", "uff", 3),
    ];
    let first = archive_records(&records).unwrap();
    let second = archive_records(&records).unwrap();
    assert_eq!(first, second, "the ZIP timestamp or entry order changed");
    let back = read_archived_records(&first).unwrap();
    assert_eq!(
        back.iter()
            .map(|record| record.id.as_str())
            .collect::<Vec<_>>(),
        ["run-1", "run-2", "run-3"]
    );
    assert_eq!(archive_records(&back).unwrap(), first);
}

#[test]
fn corrupt_workspace_archives_are_errors() {
    assert!(read_archived_records(b"not a zip").is_err());
}
