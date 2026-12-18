//! GSAS-II magnetic powder diffraction validation (Task 24.10.3).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{
    InstrumentProfile, MagneticOptions, RadiationKind, RadiationSource, magnetic_powder,
};
use xtalforge_io::read_mcif;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn magnetic_powder_matches_gsas2_magnetic_simulation() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/magnetic_powder_gsas.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let angle_tolerance = reference.tolerance("two_theta_degree").unwrap();
    let d_tolerance = reference.tolerance("d_angstrom").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_relative").unwrap();
    let mut worst_angle = 0.0_f64;
    let mut worst_d = 0.0_f64;
    let mut worst_intensity = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let mcif =
            std::fs::read_to_string(repository.join(case["mcif"].as_str().unwrap())).unwrap();
        let structure = read_mcif(&mcif).unwrap();
        let wavelength = case["wavelength"].as_f64().unwrap();
        let range = [
            case["two_theta_range"][0].as_f64().unwrap(),
            case["two_theta_range"][1].as_f64().unwrap(),
        ];
        let options = MagneticOptions {
            profile: InstrumentProfile {
                radiation: RadiationSource {
                    kind: RadiationKind::Neutron,
                    wavelength,
                },
                fwhm: 0.2,
                ..InstrumentProfile::default()
            },
            two_theta_range: range,
            step: 0.05,
            // GSAS-II uses the fixed-domain perpendicular projection; the
            // 2/3 domain average is a separate simplified model.
            domain_average: false,
            allow_missing_moments: true,
        };
        let pattern = magnetic_powder(&structure, &options).unwrap();
        let mut groups: Vec<(f64, f64, f64, usize)> = Vec::new();
        for reflection in &pattern.reflections {
            if let Some(group) = groups
                .iter_mut()
                .find(|group| (group.0 - reflection.two_theta).abs() <= 1e-6)
            {
                group.2 += reflection.intensity;
                group.3 += reflection.multiplicity;
            } else {
                groups.push((
                    reflection.two_theta,
                    reflection.d,
                    reflection.intensity,
                    reflection.multiplicity,
                ));
            }
        }
        let maximum = groups.iter().map(|group| group.2).fold(0.0_f64, f64::max);
        assert!(maximum > 0.0, "{name}: no magnetic intensity");
        let peaks = case["peaks"].as_array().unwrap();
        assert_eq!(groups.len(), peaks.len(), "{name}: peak count");
        for peak in peaks {
            let expected_angle = peak["two_theta"].as_f64().unwrap();
            let expected_d = peak["d"].as_f64().unwrap();
            let expected_multiplicity = peak["multiplicity"].as_u64().unwrap() as usize;
            let expected_intensity = peak["intensity"].as_f64().unwrap();
            let group = groups
                .iter()
                .find(|group| (group.0 - expected_angle).abs() <= angle_tolerance)
                .unwrap_or_else(|| panic!("{name}: no peak at {expected_angle}"));
            let angle_error = (group.0 - expected_angle).abs();
            let d_error = (group.1 - expected_d).abs();
            let actual = group.2 / maximum * 100.0;
            let intensity_error =
                (actual - expected_intensity).abs() / expected_intensity.abs().max(1e-6);
            worst_angle = worst_angle.max(angle_error);
            worst_d = worst_d.max(d_error);
            worst_intensity = worst_intensity.max(intensity_error);
            assert!(
                angle_error <= angle_tolerance,
                "{name}: 2theta {} vs {expected_angle}",
                group.0
            );
            assert!(
                d_error <= d_tolerance,
                "{name}: d {} vs {expected_d}",
                group.1
            );
            assert_eq!(group.3, expected_multiplicity, "{name}: multiplicity");
            assert!(
                intensity_error <= intensity_tolerance,
                "{name}: intensity {actual} vs {expected_intensity}"
            );
        }
    }
    let oracle = format!(
        "GSAS-II {} magnetic simulation",
        reference
            .tool_versions
            .get("gsas2pkg")
            .map_or("unknown", String::as_str)
    );
    let _ = record(Measurement::new(
        "magnetic_powder_gsas",
        "MnO, NiO and Fe2O3",
        "L2",
        &oracle,
        "max_two_theta_error_degree",
        worst_angle,
        angle_tolerance,
    ));
    let _ = record(Measurement::new(
        "magnetic_powder_gsas",
        "MnO, NiO and Fe2O3",
        "L2",
        &oracle,
        "max_d_error_angstrom",
        worst_d,
        d_tolerance,
    ));
    let _ = record(Measurement::new(
        "magnetic_powder_gsas",
        "MnO, NiO and Fe2O3",
        "L2",
        &oracle,
        "max_relative_intensity_error",
        worst_intensity,
        intensity_tolerance,
    ));
}
