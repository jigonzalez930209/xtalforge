//! GSAS-II pseudo-Voigt, TCH and FCJ profile comparison (Task 24.5.12).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{Caglioti, Tch, fcj_voigt_value, pseudo_voigt_value};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/diffraction/profiles.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    reference
}

fn case<'a>(reference: &'a ReferenceFile, name: &str) -> &'a serde_json::Value {
    reference
        .cases
        .iter()
        .find(|item| item["name"].as_str() == Some(name))
        .unwrap()
}

fn max_relative(actual: &[f64], expected: &[f64]) -> f64 {
    assert_eq!(actual.len(), expected.len());
    actual
        .iter()
        .zip(expected)
        .map(|(left, right)| (left - right).abs() / right.abs().max(1e-300))
        .fold(0.0_f64, f64::max)
}

#[test]
fn pseudo_voigt_matches_gsas2_point_by_point() {
    let reference = fixture();
    let tolerance = reference.tolerance("profile_relative").unwrap();
    let mut worst = 0.0_f64;
    let mut points = 0usize;
    for set in case(&reference, "pseudo_voigt")["sets"].as_array().unwrap() {
        let name = set["name"].as_str().unwrap();
        let sigma = set["sigma_deg"].as_f64().unwrap();
        let gamma = set["gamma_deg"].as_f64().unwrap();
        let offsets = set["offsets_deg"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect::<Vec<_>>();
        let expected = set["values_per_deg"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect::<Vec<_>>();
        let actual = offsets
            .iter()
            .map(|offset| pseudo_voigt_value(*offset, sigma, gamma))
            .collect::<Vec<_>>();
        let error = max_relative(&actual, &expected);
        worst = worst.max(error);
        points += actual.len();
        assert!(error <= tolerance, "{name}: pseudo-Voigt error {error}");
    }
    let _ = record(Measurement::new(
        "pseudo_voigt_gsas2",
        "four sigma/gamma sets",
        "L2",
        "GSAS-II 5.7.3 PSVOIGT",
        "max_relative_error",
        worst,
        tolerance,
    ));
    assert!(points >= 60);
}

#[test]
fn tch_matches_gsas2_point_by_point() {
    let reference = fixture();
    let tolerance = reference.tolerance("tch_relative").unwrap();
    let profile_tolerance = reference.tolerance("profile_relative").unwrap();
    let mut worst_fwhm = 0.0_f64;
    let mut worst_eta = 0.0_f64;
    let mut worst_profile = 0.0_f64;
    let mut points = 0usize;
    for set in case(&reference, "tch")["sets"].as_array().unwrap() {
        let name = set["name"].as_str().unwrap();
        let tch = Tch {
            gaussian: Caglioti {
                u: set["u"].as_f64().unwrap(),
                v: set["v"].as_f64().unwrap(),
                w: set["w"].as_f64().unwrap(),
            },
            x: set["x"].as_f64().unwrap(),
            y: set["y"].as_f64().unwrap(),
        };
        for profile in set["profiles"].as_array().unwrap() {
            let angle = profile["angle_deg"].as_f64().unwrap();
            let (fwhm, eta) = tch.width(angle);
            let expected_fwhm = profile["fwhm_deg"].as_f64().unwrap();
            let expected_eta = profile["eta"].as_f64().unwrap();
            let fwhm_error = (fwhm - expected_fwhm).abs() / expected_fwhm;
            let eta_error = (eta - expected_eta).abs() / expected_eta;
            worst_fwhm = worst_fwhm.max(fwhm_error);
            worst_eta = worst_eta.max(eta_error);
            assert!(
                fwhm_error <= tolerance,
                "{name} at {angle}: TCH FWHM error {fwhm_error}"
            );
            assert!(
                eta_error <= tolerance,
                "{name} at {angle}: TCH eta error {eta_error}"
            );
            let offsets = profile["offsets_deg"]
                .as_array()
                .unwrap()
                .iter()
                .map(|value| value.as_f64().unwrap())
                .collect::<Vec<_>>();
            let expected = profile["values_per_deg"]
                .as_array()
                .unwrap()
                .iter()
                .map(|value| value.as_f64().unwrap())
                .collect::<Vec<_>>();
            let actual = offsets
                .iter()
                .map(|offset| tch.value(angle, angle + offset))
                .collect::<Vec<_>>();
            let error = max_relative(&actual, &expected);
            worst_profile = worst_profile.max(error);
            points += actual.len();
            assert!(
                error <= profile_tolerance,
                "{name} at {angle}: TCH profile error {error}"
            );
        }
    }
    let _ = record(Measurement::new(
        "tch_gsas2",
        "two TCH instrument sets and three angles each",
        "L2",
        "GSAS-II 5.7.3 getFWHM and PSVOIGT",
        "max_relative_error",
        worst_fwhm.max(worst_eta).max(worst_profile),
        profile_tolerance,
    ));
    assert!(points >= 54);
}

#[test]
fn fcj_asymmetry_matches_gsas2_point_by_point() {
    let reference = fixture();
    let tolerance = reference.tolerance("fcj_relative").unwrap();
    let mut worst = 0.0_f64;
    let mut points = 0usize;
    for set in case(&reference, "fcj")["sets"].as_array().unwrap() {
        let name = set["name"].as_str().unwrap();
        let center = set["center"].as_f64().unwrap();
        let sigma = set["sigma"].as_f64().unwrap();
        let gamma = set["gamma"].as_f64().unwrap();
        let shl = set["shl"].as_f64().unwrap();
        let offsets = set["offsets"].as_array().unwrap();
        let expected = set["values_per_deg"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect::<Vec<_>>();
        let actual = offsets
            .iter()
            .map(|offset| {
                fcj_voigt_value(center, center + offset.as_f64().unwrap(), sigma, gamma, shl)
            })
            .collect::<Vec<_>>();
        let error = max_relative(&actual, &expected);
        worst = worst.max(error);
        points += actual.len();
        assert!(error <= tolerance, "{name}: FCJ error {error}");
    }
    let _ = record(Measurement::new(
        "fcj_gsas2",
        "three FCJ sets at 20, 60 and 110 degrees",
        "L2",
        "GSAS-II 5.7.3 psvfcj.f90 double-precision source mode",
        "max_relative_error",
        worst,
        tolerance,
    ));
    assert!(points >= 27);
}
