//! Physical constants against CODATA 2018 (Task 24.2.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_ff::{CM_PER_SQRT_EV_PER_A2_AMU, CM_TO_EV};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn relative(actual: f64, expected: f64) -> f64 {
    ((actual - expected) / expected).abs()
}

#[test]
fn derived_constants_match_codata_2018() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/element_tables.json")).unwrap();
    let tolerance = reference.tolerance("constant_relative").unwrap();
    let derived = &reference.extra["constants"]["derived"];
    let cm_to_ev = derived["cm_to_ev"].as_f64().unwrap();
    let cm_per_sqrt = derived["cm_per_sqrt_ev_per_a2_amu"].as_f64().unwrap();
    let cm_to_ev_error = relative(CM_TO_EV, cm_to_ev);
    let cm_per_sqrt_error = relative(CM_PER_SQRT_EV_PER_A2_AMU, cm_per_sqrt);
    let _ = record(Measurement::new(
        "constants",
        "CODATA 2018",
        "L2",
        "scipy.constants",
        "cm_to_ev_relative",
        cm_to_ev_error,
        tolerance,
    ));
    let _ = record(Measurement::new(
        "constants",
        "CODATA 2018",
        "L2",
        "scipy.constants",
        "cm_per_sqrt_relative",
        cm_per_sqrt_error,
        tolerance,
    ));
    assert!(
        cm_to_ev_error <= tolerance,
        "cm_to_ev error {cm_to_ev_error}"
    );
    assert!(
        cm_per_sqrt_error <= tolerance,
        "cm_per_sqrt error {cm_per_sqrt_error}"
    );
}
