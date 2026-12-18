//! Zeo++ 0.3 pore diameter parity and regression guard (Tasks 23.2.4 and 24.9.1).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_analysis::{MonteCarloPorosityOptions, monte_carlo_porosity, zeo_channel_dimension};
use xtalforge_io::read_structure;
use xtalforge_mof::{PoreOptions, pore_descriptors, zeo_radii};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn radical_voronoi_diameters_match_zeo_plus_plus() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/mof/zeo_pores.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("di_A").unwrap();
    assert_eq!(reference.tolerance("df_A").unwrap(), tolerance);
    assert_eq!(reference.tolerance("dif_A").unwrap(), tolerance);
    let hkust = read_structure(
        &std::fs::read_to_string(repository.join("tests/corpus/prepared/HKUST-1.cif")).unwrap(),
        "cif",
    )
    .unwrap();
    let radii = zeo_radii(&hkust).unwrap();
    assert!((radii["Cu"] - 1.4).abs() < 1e-12);
    assert!((radii["O"] - 1.52).abs() < 1e-12);
    let mut worst_di = 0.0_f64;
    let mut worst_df = 0.0_f64;
    let mut worst_dif = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_structure(&text, "cif").unwrap();
        let report = pore_descriptors(
            &structure,
            &PoreOptions {
                spacing: 0.8,
                zeo_radii: true,
                ..PoreOptions::default()
            },
        )
        .unwrap();
        let descriptors = &report.descriptors;
        let di = case["di"].as_f64().unwrap();
        let df = case["df"].as_f64().unwrap();
        let dif = case["dif"].as_f64().unwrap();
        let di_error = (descriptors.di - di).abs();
        let df_error = (descriptors.df - df).abs();
        let dif_error = (descriptors.dif - dif).abs();
        println!(
            "{file}: di {:.5} ({di:.5}) df {:.5} ({df:.5}) dif {:.5} ({dif:.5})",
            descriptors.di, descriptors.df, descriptors.dif
        );
        assert_eq!(descriptors.lcd, descriptors.di);
        assert_eq!(descriptors.pld, descriptors.pld_voxel);
        let expected_dimension = case["channel_dimension"].as_u64().unwrap() as usize;
        assert_eq!(
            descriptors.zeo_channel_dimension, expected_dimension,
            "{file}: Zeo++ channel dimensionality"
        );
        let structure_radii = zeo_radii(&structure).unwrap();
        assert_eq!(
            zeo_channel_dimension(&structure, &structure_radii, 1.2).unwrap(),
            expected_dimension,
            "{file}: standalone Zeo++ channel dimensionality"
        );
        assert!(descriptors.pld_voxel.is_finite() && descriptors.pld_voxel >= 0.0);
        assert!(
            di_error <= tolerance,
            "{file}: D_i error {di_error:.5} A exceeds {tolerance}"
        );
        assert!(
            df_error <= tolerance,
            "{file}: D_f error {df_error:.5} A exceeds {tolerance}"
        );
        assert!(
            dif_error <= tolerance,
            "{file}: D_if error {dif_error:.5} A exceeds {tolerance}"
        );
        worst_di = worst_di.max(di_error);
        worst_df = worst_df.max(df_error);
        worst_dif = worst_dif.max(dif_error);
        let _ = record(Measurement::new(
            "porosity",
            file,
            "L2",
            "Zeo++ 0.3 D_i",
            "di_error_A",
            di_error,
            tolerance,
        ));
        let _ = record(Measurement::new(
            "porosity",
            file,
            "L2",
            "Zeo++ 0.3 D_f",
            "df_error_A",
            df_error,
            tolerance,
        ));
        let _ = record(Measurement::new(
            "porosity",
            file,
            "L2",
            "Zeo++ 0.3 D_if",
            "dif_error_A",
            dif_error,
            tolerance,
        ));
    }
    assert_eq!(reference.cases.len(), 6);
    let _ = (worst_di, worst_df, worst_dif);
}

#[test]
fn monte_carlo_porosity_matches_zeo_plus_plus() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/mof/zeo_pores.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("mc_relative").unwrap();
    assert_eq!(tolerance, 0.02);
    let options = MonteCarloPorosityOptions::default();
    assert_eq!(options.probe_radius, 1.2);
    assert_eq!(options.surface_samples_per_atom, 1000);
    assert_eq!(options.volume_samples, 100_000);
    let mut worst = [0.0_f64; 3];
    let mut failures = Vec::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_structure(&text, "cif").unwrap();
        let radii = zeo_radii(&structure).unwrap();
        let mc = monte_carlo_porosity(&structure, &radii, &options).unwrap();
        assert_eq!(
            mc.channel_dimension,
            case["channel_dimension"].as_u64().unwrap() as usize,
            "{file}: Zeo++ channel dimensionality"
        );
        let expected = [
            ("asa_a2", mc.accessible_surface_area, "asa_relative"),
            ("av_a3", mc.accessible_volume, "av_relative"),
            ("poav_a3", mc.probe_occupiable_volume, "poav_relative"),
        ];
        for (index, (key, actual, label)) in expected.into_iter().enumerate() {
            let recorded = case[key].as_f64().unwrap();
            let error = (actual - recorded).abs() / recorded.abs().max(1.0);
            println!("{file}: {key} {actual:.6} vs {recorded:.6} ({error:.5})");
            if error > tolerance {
                failures.push(format!("{file}: {label} {error:.5} exceeds {tolerance}"));
            }
            worst[index] = worst[index].max(error);
            for capability in ["porosity", "mof_pores"] {
                let _ = record(Measurement::new(
                    capability,
                    file,
                    "L2",
                    "Zeo++ 0.3 Monte Carlo",
                    label,
                    error,
                    tolerance,
                ));
            }
        }
    }
    assert!(failures.is_empty(), "{}", failures.join("; "));
    assert_eq!(reference.cases.len(), 6);
    let _ = worst;
}
