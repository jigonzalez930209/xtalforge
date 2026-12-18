//! Calculated PXRD against pymatgen (Task 24.5.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_analysis::{PxrdOptions, Radiation, calculate_pxrd};
use xtalforge_io::read_cif;
use xtalforge_testkit::pattern::{PatternPeak, compare_patterns};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn pxrd_positions_and_intensities_match_pymatgen() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/diffraction/pxrd_cuka.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let position_tolerance = reference.tolerance("position_deg").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_relative").unwrap();
    let pearson_tolerance = reference.tolerance("pearson").unwrap();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let pattern = calculate_pxrd(
            &structure,
            &PxrdOptions {
                radiation: Radiation::CuKa,
                two_theta_range: [5.0, 80.0],
                step: 0.02,
                fwhm: 0.1,
            },
        )
        .unwrap();
        let reference_peaks: Vec<PatternPeak> = case["peaks"]
            .as_array()
            .unwrap()
            .iter()
            .map(|peak| {
                PatternPeak::new(
                    peak["two_theta"].as_f64().unwrap(),
                    peak["intensity"].as_f64().unwrap(),
                )
            })
            .collect();
        let maximum = pattern
            .reflections
            .iter()
            .map(|reflection| reflection.intensity)
            .fold(0.0_f64, f64::max);
        // pymatgen merges every reflection with the same 2 theta into one
        // powder peak; group the reflection list the same way before
        // comparing (the sampled profile already sums the profiles).
        let mut grouped: Vec<(f64, f64)> = Vec::new();
        for reflection in &pattern.reflections {
            let intensity = 100.0 * reflection.intensity / maximum;
            match grouped.last_mut() {
                Some((position, total)) if (reflection.two_theta - *position).abs() < 1e-6 => {
                    *total += intensity;
                }
                _ => grouped.push((reflection.two_theta, intensity)),
            }
        }
        let grouped_maximum = grouped
            .iter()
            .map(|(_, intensity)| *intensity)
            .fold(0.0_f64, f64::max);
        let candidate: Vec<PatternPeak> = grouped
            .into_iter()
            .map(|(position, intensity)| {
                PatternPeak::new(position, 100.0 * intensity / grouped_maximum)
            })
            .collect();
        let comparison =
            compare_patterns(&reference_peaks, &candidate, position_tolerance, 1e-6).unwrap();
        let _ = record(Measurement::new(
            "pxrd",
            file,
            "L2",
            "pymatgen 2026.10.24",
            "unmatched_peaks",
            comparison.unmatched.len() as f64,
            0.5,
        ));
        let _ = record(Measurement::new(
            "pxrd",
            file,
            "L2",
            "pymatgen 2026.10.24",
            "max_position_deg",
            comparison.worst_position_error,
            position_tolerance,
        ));
        let _ = record(Measurement::new(
            "pxrd",
            file,
            "L2",
            "pymatgen 2026.10.24",
            "pearson",
            (1.0 - comparison.pearson).abs(),
            (1.0 - pearson_tolerance).abs(),
        ));
        let _ = record(Measurement::new(
            "pxrd",
            file,
            "L2",
            "pymatgen 2026.10.24",
            "rwp",
            comparison.rwp,
            intensity_tolerance,
        ));
        if file.contains("quartz") {
            println!(
                "REF {:?}",
                reference_peaks
                    .iter()
                    .map(|p| (p.position.round() * 0.0 + p.position, p.intensity))
                    .collect::<Vec<_>>()
            );
            println!(
                "CAND {:?}",
                candidate
                    .iter()
                    .map(|p| (p.position, p.intensity))
                    .collect::<Vec<_>>()
            );
        }
        assert_eq!(
            reference_peaks.len(),
            candidate.len(),
            "{file}: {} reference peaks vs {} reflections",
            reference_peaks.len(),
            candidate.len()
        );
        assert!(
            comparison.unmatched.is_empty() && comparison.extra.is_empty(),
            "{file}: unmatched {:?}, extra {:?}",
            comparison.unmatched,
            comparison.extra
        );
        assert!(
            comparison.worst_position_error <= position_tolerance,
            "{file}: worst position error {:.3e}",
            comparison.worst_position_error
        );
        assert!(
            comparison.pearson >= pearson_tolerance,
            "{file}: Pearson {:.9}",
            comparison.pearson
        );
        assert!(
            comparison.rwp <= intensity_tolerance,
            "{file}: Rwp {:.3e}",
            comparison.rwp
        );
    }
}
