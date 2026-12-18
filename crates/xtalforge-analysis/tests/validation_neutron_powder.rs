//! Neutron powder patterns against pymatgen (Task 24.10.1).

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

fn fixture() -> ReferenceFile {
    let repository = root();
    ReferenceFile::load(repository.join("tests/reference/materials/neutron_powder.json")).unwrap()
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
    let mut builder = StructureBuilder::new("neutron", Lattice::new(matrix).unwrap());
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
fn neutron_powder_matches_pymatgen() {
    let reference = fixture();
    let angle_tolerance = reference.tolerance("two_theta_degree").unwrap();
    let intensity_tolerance = reference.tolerance("intensity_relative").unwrap();
    let mut worst_angle = 0.0_f64;
    let mut worst_intensity = 0.0_f64;
    for case in &reference.cases {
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
        let peaks = case["peaks"].as_array().unwrap();
        let mut groups: Vec<(f64, f64, usize)> = Vec::new();
        for reflection in &pattern.reflections {
            if let Some(group) = groups
                .iter_mut()
                .find(|group| (group.0 - reflection.two_theta).abs() <= angle_tolerance)
            {
                group.1 += reflection.intensity;
                group.2 += reflection.multiplicity;
            } else {
                groups.push((
                    reflection.two_theta,
                    reflection.intensity,
                    reflection.multiplicity,
                ));
            }
        }
        assert_eq!(groups.len(), peaks.len(), "{}: family count", case["name"]);
        let maximum = groups.iter().map(|group| group.1).fold(0.0_f64, f64::max);
        for peak in peaks {
            let expected_angle = peak["two_theta"].as_f64().unwrap();
            let group = groups
                .iter()
                .find(|group| (group.0 - expected_angle).abs() <= angle_tolerance)
                .unwrap_or_else(|| panic!("{}: no family at {expected_angle}", case["name"]));
            let angle_error = (group.0 - expected_angle).abs();
            worst_angle = worst_angle.max(angle_error);
            assert!(
                angle_error <= angle_tolerance,
                "{}: 2theta {} vs {expected_angle}",
                case["name"],
                group.0
            );
            let actual = group.1 / maximum * 100.0;
            let expected = peak["intensity"].as_f64().unwrap();
            let error = (actual - expected).abs() / expected.abs().max(1e-6);
            worst_intensity = worst_intensity.max(error);
            assert!(
                error <= intensity_tolerance,
                "{}: intensity {actual} vs {expected}",
                case["name"]
            );
        }
    }
    let _ = record(Measurement::new(
        "neutron_powder",
        "NaCl, Si, CaF2 and LiH",
        "L2",
        "pymatgen 2026.10.24 NDCalculator",
        "max_two_theta_error_degree",
        worst_angle,
        angle_tolerance,
    ));
    let _ = record(Measurement::new(
        "neutron_powder",
        "NaCl, Si, CaF2 and LiH",
        "L2",
        "pymatgen 2026.10.24 NDCalculator",
        "max_relative_intensity_error",
        worst_intensity,
        intensity_tolerance,
    ));
}
