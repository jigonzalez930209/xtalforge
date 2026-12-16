//! RASPA 2.0.50 Widom insertion parity on five CoRE frameworks (Task 24.9.2).
//!
//! The generator ran the deterministic in-tree `mof_widom` and the exported
//! force field through RASPA's Widom mode for CH4, CO2 and N2 on five CoRE
//! MOF 2019 structures. Both codes use direct truncated Coulomb
//! electrostatics, a 15 A Lennard-Jones/Coulomb cutoff and no tail
//! corrections. Each case is checked in its own test so the test harness can
//! evaluate the 15 deterministic runs in parallel; the contract test checks
//! the fixture coverage, schema and recorded sigma bounds without recomputing.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_io::read_structure;
use xtalforge_mof::{WidomOptions, raspa_input, widom_insertion};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn field(case: &serde_json::Value, key: &str) -> f64 {
    case[key]
        .as_f64()
        .unwrap_or_else(|| panic!("missing numeric field {key} in {case}"))
}

fn relative_error(actual: f64, recorded: f64) -> f64 {
    if recorded == 0.0 {
        actual.abs()
    } else {
        ((actual - recorded) / recorded).abs()
    }
}

fn fixture() -> ReferenceFile {
    let repository = root();
    let reference = ReferenceFile::load(repository.join("tests/reference/mof/widom.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    reference
}

fn recorded_sigmas(case: &serde_json::Value) -> (f64, f64) {
    let combined_henry = (field(case, "in_tree_henry_error").powi(2)
        + field(case, "raspa_rosenbluth_weight_error").powi(2))
    .sqrt();
    let henry = (field(case, "in_tree_henry") - field(case, "raspa_rosenbluth_weight")).abs()
        / combined_henry.max(1e-300);
    let combined_energy = (field(case, "in_tree_mean_energy_error_eV").powi(2)
        + field(case, "raspa_mean_energy_error_eV").powi(2))
    .sqrt();
    let energy = (field(case, "in_tree_mean_energy_eV") - field(case, "raspa_mean_energy_eV"))
        .abs()
        / combined_energy.max(1e-300);
    (henry, energy)
}

#[test]
fn the_widom_fixture_records_fifteen_core_cases() {
    let reference = fixture();
    let henry_limit = reference.tolerance("henry_sigma").unwrap();
    let energy_limit = reference.tolerance("energy_sigma").unwrap();
    assert_eq!(reference.cases.len(), 15);
    let mut files = std::collections::BTreeSet::new();
    let mut guests = std::collections::BTreeMap::<&str, usize>::new();
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let guest = case["guest"].as_str().unwrap();
        files.insert(file);
        *guests.entry(guest).or_default() += 1;
        assert_eq!(
            case["raspa_warnings"].as_u64(),
            Some(0),
            "{file} {guest}: RASPA warnings"
        );
        assert_eq!(
            case["raspa_returncode"].as_i64(),
            Some(0),
            "{file} {guest}: RASPA exit code"
        );
        assert!(field(case, "temperature_K") > 0.0);
        assert!(field(case, "pressure_bar") > 0.0);
        assert!(case["cycles"].as_u64().is_some());
        assert!(case["samples"].as_u64().is_some());
        assert!(case["unit_cells"].as_str().is_some());
        let (henry_sigma, energy_sigma) = recorded_sigmas(case);
        assert!(
            henry_sigma <= henry_limit,
            "{file} {guest}: recorded Henry sigma {henry_sigma:.3}"
        );
        assert!(
            energy_sigma <= energy_limit,
            "{file} {guest}: recorded energy sigma {energy_sigma:.3}"
        );
    }
    assert_eq!(files.len(), 5);
    assert_eq!(guests.len(), 3);
    for (guest, count) in guests {
        assert_eq!(count, 5, "{guest}");
    }
}

fn check_case(file_suffix: &str, guest: &str) {
    let repository = root();
    let reference = fixture();
    let case = reference
        .cases
        .iter()
        .find(|case| {
            case["file"]
                .as_str()
                .is_some_and(|path| path.ends_with(file_suffix))
                && case["guest"].as_str() == Some(guest)
        })
        .unwrap_or_else(|| panic!("missing fixture case {file_suffix} {guest}"));
    let file = case["file"].as_str().unwrap();
    let temperature = field(case, "temperature_K");
    let pressure = field(case, "pressure_bar");
    let samples = case["samples"].as_u64().unwrap() as usize;
    let seed = case["seed"].as_u64().unwrap();
    let text = std::fs::read_to_string(repository.join(file)).unwrap();
    let structure = read_structure(&text, "cif").unwrap();
    let result = widom_insertion(
        &structure,
        guest,
        &WidomOptions {
            temperature,
            samples,
            seed,
        },
    )
    .unwrap();
    assert_eq!(result.guest, guest);
    assert_eq!(result.samples, samples);
    for (actual, key) in [
        (result.henry, "in_tree_henry"),
        (result.henry_error, "in_tree_henry_error"),
        (result.mean_energy, "in_tree_mean_energy_eV"),
        (result.mean_energy_error, "in_tree_mean_energy_error_eV"),
        (result.heat_of_adsorption, "in_tree_heat_of_adsorption_eV"),
    ] {
        let error = relative_error(actual, field(case, key));
        assert!(error <= 1e-9, "{file} {guest}: {key} drifted by {error}");
    }
    let raspa_henry = field(case, "raspa_rosenbluth_weight");
    let raspa_henry_error = field(case, "raspa_rosenbluth_weight_error");
    let combined_henry = (result.henry_error.powi(2) + raspa_henry_error.powi(2)).sqrt();
    let henry_sigma = (result.henry - raspa_henry).abs() / combined_henry.max(1e-300);
    let henry_limit = reference.tolerance("henry_sigma").unwrap();
    assert!(
        henry_sigma <= henry_limit,
        "{file} {guest}: Henry z = {henry_sigma:.3} (RASPA {raspa_henry:.5e} +/- {raspa_henry_error:.5e}, tree {:.5e} +/- {:.5e})",
        result.henry,
        result.henry_error
    );
    let raspa_energy = field(case, "raspa_mean_energy_eV");
    let raspa_energy_error = field(case, "raspa_mean_energy_error_eV");
    let combined_energy = (result.mean_energy_error.powi(2) + raspa_energy_error.powi(2)).sqrt();
    let energy_sigma = (result.mean_energy - raspa_energy).abs() / combined_energy.max(1e-300);
    let energy_limit = reference.tolerance("energy_sigma").unwrap();
    assert!(
        energy_sigma <= energy_limit,
        "{file} {guest}: energy z = {energy_sigma:.3} (RASPA {raspa_energy:.5} +/- {raspa_energy_error:.5}, tree {:.5} +/- {:.5})",
        result.mean_energy,
        result.mean_energy_error
    );
    let files = raspa_input(&structure, guest, temperature, pressure).unwrap();
    let unit_cells = case["unit_cells"].as_str().unwrap();
    assert!(
        files
            .simulation_input
            .contains(&format!("UnitCells                   {unit_cells}")),
        "{file} {guest}: unit cells changed"
    );
    for setting in [
        "RandomSeed                  20261210",
        "ChargeMethod                CoulombTruncated",
        "CutOffVDW                   15",
        "CutOffCoulomb               15",
    ] {
        assert!(
            files.simulation_input.contains(setting),
            "{file} {guest}: missing {setting}"
        );
    }
    assert!(
        files
            .mixing_rules
            .contains("# general rule for shifted vs truncated\ntruncated"),
        "{file} {guest}: the LJ potential is not truncated"
    );
    assert!(
        files
            .mixing_rules
            .contains("# general rule tailcorrections\nno"),
        "{file} {guest}: tail corrections are not disabled"
    );
    let _ = record(Measurement::new(
        "mof_widom_raspa",
        format!("{file} {guest}"),
        "L2",
        "RASPA 2.0.50 Widom mode, direct truncated Coulomb/LJ",
        "henry_sigma",
        henry_sigma,
        henry_limit,
    ));
    let _ = record(Measurement::new(
        "mof_widom_raspa_energy",
        format!("{file} {guest}"),
        "L2",
        "RASPA 2.0.50 Widom mode, direct truncated Coulomb/LJ",
        "energy_sigma",
        energy_sigma,
        energy_limit,
    ));
}

macro_rules! widom_case {
    ($name:ident, $file:literal, $guest:literal) => {
        #[test]
        fn $name() {
            check_case($file, $guest);
        }
    };
}

widom_case!(ahokaj_ch4, "AHOKAJ_clean_pacman.cif", "CH4");
widom_case!(ahokaj_co2, "AHOKAJ_clean_pacman.cif", "CO2");
widom_case!(ahokaj_n2, "AHOKAJ_clean_pacman.cif", "N2");
widom_case!(aguwuv_ch4, "AGUWUV_clean_pacman.cif", "CH4");
widom_case!(aguwuv_co2, "AGUWUV_clean_pacman.cif", "CO2");
widom_case!(aguwuv_n2, "AGUWUV_clean_pacman.cif", "N2");
widom_case!(abavij_ch4, "ABAVIJ_clean_pacman.cif", "CH4");
widom_case!(abavij_co2, "ABAVIJ_clean_pacman.cif", "CO2");
widom_case!(abavij_n2, "ABAVIJ_clean_pacman.cif", "N2");
widom_case!(elofiu_ch4, "ELOFIU_charged_pacman.cif", "CH4");
widom_case!(elofiu_co2, "ELOFIU_charged_pacman.cif", "CO2");
widom_case!(elofiu_n2, "ELOFIU_charged_pacman.cif", "N2");
widom_case!(irisad01_ch4, "IRISAD01_charged_pacman.cif", "CH4");
widom_case!(irisad01_co2, "IRISAD01_charged_pacman.cif", "CO2");
widom_case!(irisad01_n2, "IRISAD01_charged_pacman.cif", "N2");
