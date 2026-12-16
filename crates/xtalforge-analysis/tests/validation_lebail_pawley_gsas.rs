//! GSAS-II Le Bail and Pawley cross-check (Task 24.5.14).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::f64::consts::{LN_2, PI};
use std::path::{Path, PathBuf};

use xtalforge_analysis::{
    LebailOptions, PawleyOptions, ProfileKind, PxrdOptions, Radiation, calculate_pxrd, le_bail,
    pawley_refine,
};
use xtalforge_io::{PatternPoint, read_cif};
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
        ReferenceFile::load(repository.join("tests/reference/diffraction/lebail_pawley.json"))
            .unwrap();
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

fn pattern(path: &Path) -> Vec<PatternPoint> {
    std::fs::read_to_string(path)
        .unwrap()
        .lines()
        .map(|line| {
            let mut fields = line.split_whitespace();
            let two_theta = fields.next().unwrap().parse::<f64>().unwrap();
            let intensity = fields.next().unwrap().parse::<f64>().unwrap();
            let uncertainty = fields.next().unwrap().parse::<f64>().unwrap();
            PatternPoint {
                two_theta,
                intensity,
                uncertainty: Some(uncertainty),
            }
        })
        .collect()
}

fn structure(case: &serde_json::Value) -> xtalforge_core::Structure {
    let text = std::fs::read_to_string(root().join(case["structure"].as_str().unwrap())).unwrap();
    read_cif(&text).unwrap()
}

fn hkl(value: &serde_json::Value) -> [i32; 3] {
    let indices = value.as_array().unwrap();
    [
        indices[0].as_i64().unwrap() as i32,
        indices[1].as_i64().unwrap() as i32,
        indices[2].as_i64().unwrap() as i32,
    ]
}

fn combined(first: f64, second: f64) -> f64 {
    (first * first + second * second).sqrt()
}

#[test]
fn le_bail_matches_gsas2_intensities_and_rwp() {
    let reference = fixture();
    let case = case(&reference, "le_bail");
    let fwhm = case["fwhm_deg"].as_f64().unwrap();
    let observed = pattern(&root().join(case["pattern"].as_str().unwrap()));
    let structure = structure(case);
    let result = le_bail(
        &structure,
        &observed,
        &LebailOptions {
            kind: ProfileKind::Gaussian,
            fwhm,
            ..LebailOptions::default()
        },
    )
    .unwrap();
    let rwp_tolerance = reference.tolerance("rwp_percentage_points").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_combined_esd").unwrap();
    let rwp_error = (result.rwp * 100.0 - case["rwp_percent"].as_f64().unwrap()).abs();
    assert!(
        rwp_error <= rwp_tolerance,
        "Le Bail Rwp error {rwp_error} percentage points exceeds {rwp_tolerance}"
    );
    let _ = record(Measurement::new(
        "lebail_gsas2",
        "le_bail",
        "L2",
        "GSAS-II v5.11.2 Le Bail",
        "rwp_percentage_points",
        rwp_error,
        rwp_tolerance,
    ));

    // xtalforge's Le Bail intensities are unit-height profile amplitudes; the
    // integrated area of a Gaussian is FWHM * sqrt(pi / (4 ln 2)) times that.
    let area_factor = fwhm * (PI / (4.0 * LN_2)).sqrt();
    let expected = calculate_pxrd(
        &structure,
        &PxrdOptions {
            radiation: Radiation::CuKa,
            two_theta_range: [
                observed.first().unwrap().two_theta,
                observed.last().unwrap().two_theta,
            ],
            step: 0.02,
            fwhm,
        },
    )
    .unwrap();
    assert_eq!(result.intensities.len(), expected.reflections.len());
    let mut worst = 0.0_f64;
    for reflection in case["reflections"].as_array().unwrap() {
        let hkl = hkl(&reflection["hkl"]);
        let index = expected
            .reflections
            .iter()
            .position(|item| item.hkl == hkl)
            .expect("reflection hkl present");
        let found = result.intensities[index] * area_factor;
        let esd = result.intensity_esds[index] * area_factor;
        let target = reflection["intensity"].as_f64().unwrap();
        let error = (found - target).abs();
        worst = worst.max(error / esd);
        assert!(
            error <= intensity_tolerance * esd,
            "{hkl:?}: {found} vs {target}, error {error}, esd {esd}"
        );
    }
    let _ = record(Measurement::new(
        "lebail_gsas2",
        "le_bail",
        "L2",
        "GSAS-II v5.11.2 Le Bail",
        "intensity_error_in_esd",
        worst,
        intensity_tolerance,
    ));
}

#[test]
fn pawley_matches_gsas2_cell_zero_rwp_and_intensities() {
    let reference = fixture();
    let case = case(&reference, "pawley");
    let fwhm = case["fwhm_deg"].as_f64().unwrap();
    let observed = pattern(&root().join(case["pattern"].as_str().unwrap()));
    let structure = structure(case);
    let result = pawley_refine(
        &structure,
        &observed,
        &PawleyOptions {
            kind: ProfileKind::Gaussian,
            fwhm,
            background_order: 1,
            refine_cell: true,
            refine_zero: true,
            ..PawleyOptions::default()
        },
    )
    .unwrap();
    let parameter_tolerance = reference.tolerance("parameter_combined_esd").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_combined_esd").unwrap();
    let rwp_tolerance = reference.tolerance("rwp_percentage_points").unwrap();

    let expected_cell = case["cell"].as_array().unwrap();
    let expected_cell_esds = case["cell_esds"].as_array().unwrap();
    let mut worst_cell = 0.0_f64;
    for index in 0..6 {
        let target = expected_cell[index].as_f64().unwrap();
        let target_esd = expected_cell_esds[index].as_f64().unwrap();
        let error = (result.cell[index] - target).abs();
        let esd = combined(result.cell_esds[index], target_esd);
        let z = if esd > 0.0 { error / esd } else { error };
        worst_cell = worst_cell.max(z);
        assert!(
            error <= parameter_tolerance * esd.max(1e-12),
            "cell component {index}: {} vs {target}, error {error}, combined esd {esd}",
            result.cell[index]
        );
    }
    let _ = record(Measurement::new(
        "pawley_gsas2",
        "pawley",
        "L2",
        "GSAS-II v5.11.2 Pawley",
        "cell_error_in_combined_esd",
        worst_cell,
        parameter_tolerance,
    ));

    let zero_target = case["zero_shift_deg"].as_f64().unwrap();
    let zero_target_esd = case["zero_shift_esd_deg"].as_f64().unwrap();
    let zero_esd = combined(result.zero_shift_esd, zero_target_esd);
    let zero_error = (result.zero_shift - zero_target).abs();
    let zero_z = zero_error / zero_esd;
    assert!(
        zero_error <= parameter_tolerance * zero_esd,
        "zero shift {} vs {zero_target}, error {zero_error}, combined esd {zero_esd}",
        result.zero_shift
    );
    let _ = record(Measurement::new(
        "pawley_gsas2",
        "pawley",
        "L2",
        "GSAS-II v5.11.2 Pawley",
        "zero_error_in_combined_esd",
        zero_z,
        parameter_tolerance,
    ));

    let rwp_error = (result.rwp * 100.0 - case["rwp_percent"].as_f64().unwrap()).abs();
    assert!(
        rwp_error <= rwp_tolerance,
        "Pawley Rwp error {rwp_error} percentage points exceeds {rwp_tolerance}"
    );
    let _ = record(Measurement::new(
        "pawley_gsas2",
        "pawley",
        "L2",
        "GSAS-II v5.11.2 Pawley",
        "rwp_percentage_points",
        rwp_error,
        rwp_tolerance,
    ));

    let expected = case["reflections"].as_array().unwrap();
    assert_eq!(result.reflections.len(), expected.len());
    let mut worst = 0.0_f64;
    for reflection in expected {
        let hkl = hkl(&reflection["hkl"]);
        let found = result
            .reflections
            .iter()
            .find(|item| item.hkl == hkl)
            .expect("reflection hkl present");
        let target = reflection["intensity"].as_f64().unwrap();
        let target_esd = reflection["esd"].as_f64().unwrap();
        let error = (found.intensity - target).abs();
        let esd = combined(found.esd, target_esd);
        worst = worst.max(error / esd);
        assert!(
            error <= intensity_tolerance * esd,
            "{hkl:?}: {} vs {target}, error {error}, combined esd {esd}",
            found.intensity
        );
    }
    let _ = record(Measurement::new(
        "pawley_gsas2",
        "pawley",
        "L2",
        "GSAS-II v5.11.2 Pawley",
        "intensity_error_in_combined_esd",
        worst,
        intensity_tolerance,
    ));
}
