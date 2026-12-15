//! Published MOF and zeolite BET/pore benchmarks (Task 24.9.6).
//!
//! The published values are the oracle; the geometric values are recorded
//! deviations, not pass/fail gates. The test checks that the recomputed
//! geometric numbers repeat the committed fixture.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_io::read_structure;
use xtalforge_mof::{PoreOptions, pore_descriptors};
use xtalforge_testkit::ReferenceFile;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn relative(actual: f64, recorded: f64) -> f64 {
    if recorded == 0.0 {
        actual.abs()
    } else {
        ((actual - recorded) / recorded).abs()
    }
}

#[test]
fn geometric_areas_and_pores_repeat_the_recorded_benchmarks() {
    let repository = root();
    let reference = ReferenceFile::load(
        repository.join("tests/reference/materials/experimental_benchmarks.json"),
    )
    .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("geometric_repeatability").unwrap();
    let mut compared = 0usize;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let file = case["file"].as_str().unwrap();
        let published = &case["published"];
        let bet = published["bet_m2_g"].as_f64().unwrap();
        let pore = published["pore_diameter_a"].as_f64().unwrap();
        assert!(bet > 0.0, "{name}: published BET must be positive");
        assert!(pore > 0.0, "{name}: published pore must be positive");
        assert!(
            published["bet_doi"]
                .as_str()
                .is_some_and(|value| !value.is_empty()),
            "{name}: BET DOI"
        );
        assert!(
            published["pore_doi"]
                .as_str()
                .is_some_and(|value| !value.is_empty()),
            "{name}: pore DOI"
        );
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_structure(&text, "cif").unwrap();
        let report = pore_descriptors(
            &structure,
            &PoreOptions {
                spacing: case["spacing_a"].as_f64().unwrap(),
                probe_radius: case["probe_radius_a"].as_f64().unwrap(),
                channel_probe: case["probe_radius_a"].as_f64().unwrap(),
                zeo_radii: false,
            },
        )
        .unwrap();
        let descriptors = &report.descriptors;
        let geometric = &case["geometric"];
        let mut worst = 0.0_f64;
        for (actual, recorded, label) in [
            (
                descriptors.asa_m2_g,
                geometric["asa_m2_g"].as_f64().unwrap(),
                "asa_m2_g",
            ),
            (descriptors.lcd, geometric["lcd_a"].as_f64().unwrap(), "lcd"),
            (descriptors.pld, geometric["pld_a"].as_f64().unwrap(), "pld"),
            (
                descriptors.void_fraction,
                geometric["void_fraction"].as_f64().unwrap(),
                "void_fraction",
            ),
            (
                descriptors.density,
                geometric["density_g_cm3"].as_f64().unwrap(),
                "density",
            ),
        ] {
            let error = relative(actual, recorded);
            worst = worst.max(error);
            assert!(
                error <= tolerance,
                "{name}: {label} {actual} vs recorded {recorded} ({error})"
            );
        }
        assert_eq!(
            descriptors.channel_dimension,
            geometric["channel_dimension"].as_u64().unwrap() as usize,
            "{name}: channel dimension"
        );
        let pore_actual = if published["pore_kind"] == "lcd" {
            descriptors.lcd
        } else {
            descriptors.pld
        };
        let asa_deviation = (descriptors.asa_m2_g - bet) / bet;
        let pore_deviation = (pore_actual - pore) / pore;
        let recorded_asa = case["deviations"]["asa_vs_bet_relative"].as_f64().unwrap();
        let recorded_pore = case["deviations"]["pore_relative"].as_f64().unwrap();
        assert!(
            (asa_deviation - recorded_asa).abs() <= tolerance,
            "{name}: ASA deviation"
        );
        assert!(
            (pore_deviation - recorded_pore).abs() <= tolerance,
            "{name}: pore deviation"
        );
        assert!(asa_deviation.is_finite() && pore_deviation.is_finite());
        compared += 1;
    }
    assert_eq!(compared, 10);
}
