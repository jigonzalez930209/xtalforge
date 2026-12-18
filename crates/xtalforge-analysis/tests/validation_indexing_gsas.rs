//! M20/F_N against GSAS-II and the independent Smith-Snyder reference
//! (Task 24.5.13).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use serde_json::Value;
use xtalforge_analysis::{CellMetric, Peak, figures_of_merit};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

const GOLDEN: &str = include_str!("../../../tests/golden/phase-7/indexing/cells.json");

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn cell(entry: &Value) -> CellMetric {
    let cell = &entry["cell"];
    let value = |key: &str| cell[key].as_f64().unwrap();
    CellMetric::new(
        value("a"),
        value("b"),
        value("c"),
        value("alpha"),
        value("beta"),
        value("gamma"),
    )
}

#[test]
fn figures_of_merit_match_gsas2_m20_and_the_f_n_reference() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/diffraction/indexing_fom.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let m20_tolerance = reference.tolerance("m20_relative").unwrap();
    let f_n_tolerance = reference.tolerance("f_n_relative").unwrap();
    let golden: Value = serde_json::from_str(GOLDEN).unwrap();
    assert_eq!(reference.cases.len(), 5);
    let mut worst_m20 = 0.0_f64;
    let mut worst_f_n = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        assert!(
            case["indexed"].as_bool().unwrap(),
            "{name}: GSAS-II not indexed"
        );
        assert_eq!(case["x20"].as_u64().unwrap(), 0, "{name}: X20");
        let entry = golden["cells"]
            .as_array()
            .unwrap()
            .iter()
            .find(|entry| entry["name"].as_str() == Some(name))
            .unwrap_or_else(|| panic!("missing golden cell {name}"));
        let wavelength = entry["wavelength"].as_f64().unwrap();
        let tolerance = entry["tolerance"].as_f64().unwrap();
        let peaks: Vec<Peak> = entry["peaks"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| Peak {
                two_theta: value.as_f64().unwrap(),
                intensity: 1.0,
                fwhm: 0.1,
            })
            .collect();
        let found = figures_of_merit(&cell(entry), &peaks, wavelength, tolerance).unwrap();
        assert_eq!(
            found.n20,
            entry["figures"]["n20"].as_u64().unwrap() as usize,
            "{name}: N20"
        );
        let matched_window = peaks.len().min(20);
        assert_eq!(matched_window, 20, "{name}: short window");
        // GSAS-II 5.11.2 defines M20 = Q20 / (2 * sum |dQ|) over the first
        // twenty observed reflections, with no N20 factor; all first twenty
        // are indexed here and X20 = 0, so its value is our de Wolff M20
        // multiplied by N20 / 20.
        let predicted_gsas = found.m20 * found.n20 as f64 / matched_window as f64;
        let target = case["m20"].as_f64().unwrap();
        let m20_error = (predicted_gsas - target).abs() / target.abs().max(1e-300);
        worst_m20 = worst_m20.max(m20_error);
        assert!(
            m20_error <= m20_tolerance,
            "{name}: GSAS-II M20 {predicted_gsas} vs {target}, relative error {m20_error:.3e}"
        );
        let independent_f_n = entry["figures"]["f_n"].as_f64().unwrap();
        let f_n_error = (found.f_n - independent_f_n).abs() / independent_f_n.abs().max(1e-300);
        worst_f_n = worst_f_n.max(f_n_error);
        assert!(
            f_n_error <= f_n_tolerance,
            "{name}: F_N {} vs independent reference {independent_f_n}, relative error {f_n_error:.3e}",
            found.f_n
        );
    }
    let _ = record(Measurement::new(
        "powder_index",
        "five calculated catalogue cells",
        "L2",
        "GSAS-II 5.11.2 calc_M20 (N20/20 convention)",
        "max_m20_relative_error_from_gsas2",
        worst_m20,
        m20_tolerance,
    ));
    let _ = record(Measurement::new(
        "powder_index",
        "five calculated catalogue cells",
        "L2",
        "Smith-Snyder independent reference (GSAS-II has no F_N)",
        "max_f_n_relative_error",
        worst_f_n,
        f_n_tolerance,
    ));
}
