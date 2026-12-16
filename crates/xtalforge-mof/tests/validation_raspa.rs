//! RASPA 2.0.50 GCMC parity for the exported input sets (Task 24.9.4).
//!
//! The generator wrote each `mof_raspa` export unmodified, ran `simulate`,
//! and stored the RASPA and in-tree loadings, energies and block errors. The
//! test reruns the in-tree isotherm from the same corpus CIF and checks that
//! it agrees with RASPA within three combined standard errors. It also
//! verifies that the export still carries the settings that were run.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_io::read_structure;
use xtalforge_mof::raspa_input;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn the_exported_raspa_runs_match_the_in_tree_isotherm() {
    let repository = root();
    let reference = ReferenceFile::load(repository.join("tests/reference/mof/raspa.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let sigma_limit = reference.tolerance("combined_sigma").unwrap();
    let energy_limit = reference.tolerance("energy_sigma").unwrap();
    assert_eq!(reference.cases.len(), 5);
    let mut worst_loading = 0.0_f64;
    let mut worst_energy = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_structure(&text, "cif").unwrap();
        assert_eq!(
            case["raspa_warnings"].as_u64(),
            Some(0),
            "{file}: RASPA warnings"
        );
        assert_eq!(
            case["raspa_returncode"].as_i64(),
            Some(0),
            "{file}: RASPA exit code"
        );
        let loading_recorded = case["in_tree_loading_mol_per_kg"].as_f64().unwrap();
        let loading_error_recorded = case["in_tree_loading_error_mol_per_kg"].as_f64().unwrap();
        let raspa_loading = case["raspa_loading_mol_per_kg"].as_f64().unwrap();
        let raspa_loading_error = case["raspa_loading_error_mol_per_kg"].as_f64().unwrap();
        let combined = (raspa_loading_error.powi(2) + loading_error_recorded.powi(2)).sqrt();
        let sigma = (loading_recorded - raspa_loading).abs() / combined.max(1e-12);
        worst_loading = worst_loading.max(sigma);
        assert!(
            sigma <= sigma_limit,
            "{file}: loading z = {sigma:.3} (RASPA {raspa_loading:.4} +/- {raspa_loading_error:.4}, tree {loading_recorded:.4})"
        );
        let raspa_energy = case["raspa_host_adsorbate_energy_eV"].as_f64().unwrap();
        let raspa_energy_error = case["raspa_energy_error_eV"].as_f64().unwrap();
        let tree_energy = case["in_tree_mean_energy_eV"].as_f64().unwrap();
        let tree_energy_error = case["in_tree_mean_energy_error_eV"].as_f64().unwrap();
        let energy_combined = (raspa_energy_error.powi(2) + tree_energy_error.powi(2)).sqrt();
        let energy_sigma = (tree_energy - raspa_energy).abs() / energy_combined.max(1e-12);
        worst_energy = worst_energy.max(energy_sigma);
        assert!(
            energy_sigma <= energy_limit,
            "{file}: energy z = {energy_sigma:.3} (RASPA {raspa_energy:.5} +/- {raspa_energy_error:.5}, tree {tree_energy:.5} +/- {tree_energy_error:.5})"
        );
        let pressure = case["pressure_bar"].as_f64().unwrap();
        let files = raspa_input(
            &structure,
            case["guest"].as_str().unwrap(),
            case["temperature_K"].as_f64().unwrap(),
            pressure,
        )
        .unwrap();
        let unit_cells = case["unit_cells"].as_str().unwrap();
        assert!(
            files
                .simulation_input
                .contains(&format!("UnitCells                   {unit_cells}")),
            "{file}: unit cells changed"
        );
        for setting in [
            "RandomSeed                  20261210",
            "ChargeMethod                CoulombTruncated",
            "CutOffVDW                   15",
            "CutOffCoulomb               15",
        ] {
            assert!(
                files.simulation_input.contains(setting),
                "{file}: missing {setting}"
            );
        }
        assert!(
            files
                .mixing_rules
                .contains("# general rule for shifted vs truncated\ntruncated"),
            "{file}: the LJ potential is not truncated"
        );
    }
    let _ = record(Measurement::new(
        "mof_raspa_gcmc",
        "5 MOF exports, CH4, 298 K, 1 bar",
        "L2",
        "RASPA 2.0.50, unmodified export",
        "max_loading_sigma",
        worst_loading,
        sigma_limit,
    ));
    let _ = record(Measurement::new(
        "mof_raspa_gcmc_energy",
        "5 MOF exports, CH4, 298 K, 1 bar",
        "L2",
        "RASPA 2.0.50, unmodified export",
        "max_energy_sigma",
        worst_energy,
        energy_limit,
    ));
}
