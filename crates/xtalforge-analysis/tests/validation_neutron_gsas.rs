//! Neutron powder patterns against GSAS-II (Task 24.10.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{NeutronGeometry, NeutronOptions, neutron_powder};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn structure(case: &serde_json::Value) -> Structure {
    let lattice = case["lattice"].as_array().unwrap();
    let matrix = [
        [
            lattice[0][0].as_f64().unwrap(),
            lattice[0][1].as_f64().unwrap(),
            lattice[0][2].as_f64().unwrap(),
        ],
        [
            lattice[1][0].as_f64().unwrap(),
            lattice[1][1].as_f64().unwrap(),
            lattice[1][2].as_f64().unwrap(),
        ],
        [
            lattice[2][0].as_f64().unwrap(),
            lattice[2][1].as_f64().unwrap(),
            lattice[2][2].as_f64().unwrap(),
        ],
    ];
    let mut builder = StructureBuilder::new("neutron-gsas", Lattice::new(matrix).unwrap());
    for (index, (element, position)) in case["elements"]
        .as_array()
        .unwrap()
        .iter()
        .zip(case["positions"].as_array().unwrap())
        .enumerate()
    {
        builder = builder.site(
            Site::new(
                format!("{}{}", element.as_str().unwrap(), index),
                element.as_str().unwrap(),
                [
                    position[0].as_f64().unwrap(),
                    position[1].as_f64().unwrap(),
                    position[2].as_f64().unwrap(),
                ],
            )
            .unwrap(),
        );
    }
    builder.build().unwrap()
}

#[test]
fn neutron_powder_matches_gsas2() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/neutron_powder_gsas.json"))
            .unwrap();
    reference.verify_inputs(&repository).unwrap();
    let angle_tolerance = reference.tolerance("two_theta_degree").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_relative").unwrap();
    let d_tolerance = reference.tolerance("d_angstrom").unwrap();
    let mut worst_angle = 0.0_f64;
    let mut worst_intensity = 0.0_f64;
    let mut worst_d = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let structure = structure(case);
        let wavelength = case["wavelength"].as_f64().unwrap();
        let range = [
            case["two_theta_range"][0].as_f64().unwrap(),
            case["two_theta_range"][1].as_f64().unwrap(),
        ];
        let options = NeutronOptions {
            geometry: NeutronGeometry::ConstantWavelength { wavelength },
            range,
            step: 0.05,
            ..NeutronOptions::default()
        };
        let pattern = neutron_powder(&structure, &options).unwrap();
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
        let peaks = case["peaks"].as_array().unwrap();
        assert_eq!(groups.len(), peaks.len(), "{name}: family count");
        let maximum = groups.iter().map(|group| group.2).fold(0.0_f64, f64::max);
        for peak in peaks {
            let expected_angle = peak["two_theta"].as_f64().unwrap();
            let expected_d = peak["d"].as_f64().unwrap();
            let expected_intensity = peak["intensity"].as_f64().unwrap();
            let expected_multiplicity = peak["multiplicity"].as_u64().unwrap() as usize;
            let group = groups
                .iter()
                .find(|group| (group.0 - expected_angle).abs() <= angle_tolerance)
                .unwrap_or_else(|| panic!("{name}: no family at {expected_angle}"));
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
        "GSAS-II {} simulation",
        reference
            .tool_versions
            .get("gsas2pkg")
            .map_or("unknown", String::as_str)
    );
    let _ = record(Measurement::new(
        "neutron_powder_gsas",
        "NaCl, Si, CaF2 and LiH",
        "L2",
        &oracle,
        "max_two_theta_error_degree",
        worst_angle,
        angle_tolerance,
    ));
    let _ = record(Measurement::new(
        "neutron_powder_gsas",
        "NaCl, Si, CaF2 and LiH",
        "L2",
        &oracle,
        "max_d_error_angstrom",
        worst_d,
        d_tolerance,
    ));
    let _ = record(Measurement::new(
        "neutron_powder_gsas",
        "NaCl, Si, CaF2 and LiH",
        "L2",
        &oracle,
        "max_relative_intensity_error",
        worst_intensity,
        intensity_tolerance,
    ));
}
