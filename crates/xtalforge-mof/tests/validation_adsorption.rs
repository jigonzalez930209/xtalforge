//! Guest parameters, UFF host mixing, direct summation and RASPA grids
//! (Task 24.9.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_io::read_structure;
use xtalforge_mof::{
    Guest, HostGuestForceField, KB_EV, energy_grid, force_field, guest_energy, guests,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

const COULOMB: f64 = 14.399_645_478_6;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    ReferenceFile::load(root().join("tests/reference/materials/adsorption_energy.json")).unwrap()
}

fn splitmix(seed: u64) -> impl FnMut() -> f64 {
    let mut state = seed;
    move || {
        state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        (z ^ (z >> 31)) as f64 / u64::MAX as f64
    }
}

fn multiply(first: [[f64; 3]; 3], second: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut output = [[0.0; 3]; 3];
    for row in 0..3 {
        for column in 0..3 {
            for k in 0..3 {
                output[row][column] += first[row][k] * second[k][column];
            }
        }
    }
    output
}

fn euler(angles: [f64; 3]) -> [[f64; 3]; 3] {
    let (sin_x, cos_x) = angles[0].sin_cos();
    let (sin_y, cos_y) = angles[1].sin_cos();
    let (sin_z, cos_z) = angles[2].sin_cos();
    let rx = [[1.0, 0.0, 0.0], [0.0, cos_x, -sin_x], [0.0, sin_x, cos_x]];
    let ry = [[cos_y, 0.0, sin_y], [0.0, 1.0, 0.0], [-sin_y, 0.0, cos_y]];
    let rz = [[cos_z, -sin_z, 0.0], [sin_z, cos_z, 0.0], [0.0, 0.0, 1.0]];
    multiply(rz, multiply(ry, rx))
}

fn direct_energy(
    field: &HostGuestForceField,
    guest: &Guest,
    frac: [f64; 3],
    angles: [f64; 3],
) -> f64 {
    let lattice = field.matrix[0][0];
    let rotate = euler(angles);
    let mut energy = 0.0;
    for atom in &guest.atoms {
        let offset = [
            rotate[0][0] * atom.position[0]
                + rotate[0][1] * atom.position[1]
                + rotate[0][2] * atom.position[2],
            rotate[1][0] * atom.position[0]
                + rotate[1][1] * atom.position[1]
                + rotate[1][2] * atom.position[2],
            rotate[2][0] * atom.position[0]
                + rotate[2][1] * atom.position[1]
                + rotate[2][2] * atom.position[2],
        ];
        let point = [
            frac[0] * lattice + offset[0],
            frac[1] * lattice + offset[1],
            frac[2] * lattice + offset[2],
        ];
        for host in &field.hosts {
            let mut delta = [
                point[0] - host.frac[0] * lattice,
                point[1] - host.frac[1] * lattice,
                point[2] - host.frac[2] * lattice,
            ];
            for value in &mut delta {
                *value -= lattice * (*value / lattice).round();
            }
            let distance = (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
            if distance > 15.0 {
                continue;
            }
            let sigma = 0.5 * (atom.sigma + host.sigma);
            let epsilon = (atom.epsilon_k * host.epsilon_k).sqrt();
            let ratio = sigma / distance.max(1e-6);
            let ratio6 = ratio.powi(6);
            energy += 4.0 * epsilon * (ratio6 * ratio6 - ratio6) * KB_EV;
            energy += COULOMB * atom.charge * host.charge / distance.max(1e-6);
        }
    }
    energy
}

fn charged_framework() -> Structure {
    StructureBuilder::new("charged", Lattice::cubic(32.0).unwrap())
        .site(Site::new("C1", "C", [0.10, 0.10, 0.10]).unwrap())
        .site(Site::new("O1", "O", [0.40, 0.10, 0.10]).unwrap())
        .site(Site::new("H1", "H", [0.10, 0.40, 0.10]).unwrap())
        .site(Site::new("Zn1", "Zn", [0.10, 0.10, 0.40]).unwrap())
        .build()
        .unwrap()
}

fn relative_error(actual: f64, expected: f64) -> f64 {
    (actual - expected).abs() / expected.abs().max(1e-6)
}

#[test]
fn guest_and_uff_parameters_match_their_sources() {
    let reference = fixture();
    reference.verify_inputs(root()).unwrap();
    let parameters = &reference.cases[0];
    let table = guests().unwrap();
    let expected = parameters["guests"].as_array().unwrap();
    assert_eq!(table.len(), expected.len());
    for (guest, expected) in table.iter().zip(expected) {
        assert_eq!(guest.name, expected["name"].as_str().unwrap());
        let atoms = expected["atoms"].as_array().unwrap();
        assert_eq!(guest.atoms.len(), atoms.len(), "{}", guest.name);
        for (atom, expected) in guest.atoms.iter().zip(atoms) {
            assert_eq!(atom.element, expected["element"].as_str().unwrap());
            for (position, expected) in atom
                .position
                .iter()
                .zip(expected["position"].as_array().unwrap())
            {
                assert_eq!(*position, expected.as_f64().unwrap(), "{}", guest.name);
            }
            assert_eq!(atom.sigma, expected["sigma"].as_f64().unwrap());
            assert_eq!(atom.epsilon_k, expected["epsilon_k"].as_f64().unwrap());
            assert_eq!(atom.charge, expected["charge"].as_f64().unwrap());
        }
    }
    let expected_uff = parameters["uff"].as_object().unwrap();
    let repository = root();
    let mut structures = vec![
        read_structure(
            &std::fs::read_to_string(repository.join("tests/corpus/simple/Si.cif")).unwrap(),
            "cif",
        )
        .unwrap(),
    ];
    structures.push(
        read_structure(
            &std::fs::read_to_string(repository.join("tests/corpus/prepared/MOF-5.cif")).unwrap(),
            "cif",
        )
        .unwrap(),
    );
    let mut checked = 0usize;
    let mut worst = 0.0_f64;
    for structure in &structures {
        let field = force_field(structure).unwrap();
        assert!(!field.hosts.is_empty());
        for host in &field.hosts {
            let expected = &expected_uff[&host.element];
            let sigma = expected["sigma"].as_f64().unwrap();
            let epsilon = expected["epsilon_k"].as_f64().unwrap();
            let sigma_error = (host.sigma - sigma).abs();
            let epsilon_error = relative_error(host.epsilon_k, epsilon);
            worst = worst.max(sigma_error).max(epsilon_error);
            assert!(
                sigma_error <= 1e-12,
                "{} sigma {}",
                host.element,
                host.sigma
            );
            assert!(
                epsilon_error <= 1e-12,
                "{} epsilon_k {} vs {epsilon}",
                host.element,
                host.epsilon_k
            );
            assert_eq!(field.guests.len(), table.len());
            checked += 1;
        }
    }
    assert!(checked >= 106);
    let _ = record(Measurement::new(
        "mof_forcefield_parameters",
        "TraPPE/Sun/SPC-E guests and UFF hosts (Si, MOF-5)",
        "L0",
        "published parameter tables",
        "max_relative_parameter_error",
        worst,
        1e-12,
    ));
}

#[test]
fn guest_energy_matches_direct_summation_at_1000_random_points() {
    let structure = charged_framework();
    let field = force_field(&structure).unwrap();
    let table = guests().unwrap();
    let mut random = splitmix(42);
    let mut worst = 0.0_f64;
    for _ in 0..1000 {
        let frac = [random(), random(), random()];
        let angles = [
            random() * std::f64::consts::TAU,
            random() * std::f64::consts::TAU,
            random() * std::f64::consts::TAU,
        ];
        for guest in &table {
            let actual = guest_energy(&field, guest, frac, angles);
            let expected = direct_energy(&field, guest, frac, angles);
            let error = relative_error(actual, expected);
            worst = worst.max(error);
            assert!(
                error <= 1e-8,
                "{} at {frac:?}: {actual} vs {expected}",
                guest.name
            );
        }
    }
    let _ = record(Measurement::new(
        "mof_guest_energy_direct",
        "5 guests, 1,000 random positions and orientations",
        "L1",
        "independent direct sum",
        "max_relative_error",
        worst,
        1e-8,
    ));
}

#[test]
fn energy_grid_values_match_direct_summation_and_raspa() {
    let reference = fixture();
    let direct_tolerance = reference.tolerance("direct_relative").unwrap();
    let raspa_tolerance = reference.tolerance("raspa_grid_relative").unwrap();
    let structure = charged_framework();
    let field = force_field(&structure).unwrap();
    let co2 = table_guest("CO2");
    let grid = energy_grid(&structure, "CO2", 3.2).unwrap();
    assert_eq!(grid.grid.shape, [10, 10, 10]);
    assert_eq!(grid.grid.data.len(), 1000);
    let mut worst_direct = 0.0_f64;
    let shape = grid.grid.shape;
    for index in 0..grid.grid.data.len() {
        let x = index % shape[0];
        let y = (index / shape[0]) % shape[1];
        let z = index / (shape[0] * shape[1]);
        let frac = [
            x as f64 / shape[0] as f64,
            y as f64 / shape[1] as f64,
            z as f64 / shape[2] as f64,
        ];
        let expected = direct_energy(&field, &co2, frac, [0.0; 3]);
        let error = relative_error(grid.grid.data[index], expected);
        worst_direct = worst_direct.max(error);
        assert!(error <= direct_tolerance, "grid point {index}: {error}");
    }
    assert!((grid.minimum - grid.grid.range().0).abs() <= 1e-12);
    assert!((grid.maximum - grid.grid.range().1).abs() <= 1e-12);
    let raspa = &reference.cases[1];
    let cell = raspa["cell"].as_f64().unwrap();
    let frac = [
        raspa["frac"][0].as_f64().unwrap(),
        raspa["frac"][1].as_f64().unwrap(),
        raspa["frac"][2].as_f64().unwrap(),
    ];
    let framework = StructureBuilder::new("c", Lattice::cubic(cell).unwrap())
        .site(Site::new("C1", "C", frac).unwrap())
        .build()
        .unwrap();
    let spacing = raspa["spacing"].as_f64().unwrap();
    let grid = energy_grid(&framework, raspa["guest"].as_str().unwrap(), spacing).unwrap();
    let expected = raspa["values"].as_array().unwrap();
    assert_eq!(grid.grid.shape, [10, 10, 10]);
    assert_eq!(grid.grid.data.len(), expected.len());
    let mut worst_raspa = 0.0_f64;
    for (actual, expected) in grid.grid.data.iter().zip(expected) {
        let error = relative_error(*actual, expected.as_f64().unwrap());
        worst_raspa = worst_raspa.max(error);
        assert!(
            error <= raspa_tolerance,
            "RASPA grid: {actual} vs {expected}"
        );
    }
    let _ = record(Measurement::new(
        "mof_energy_grid_direct",
        "CO2 grid 10x10x10 direct sum",
        "L1",
        "independent direct sum",
        "max_relative_error",
        worst_direct,
        direct_tolerance,
    ));
    let _ = record(Measurement::new(
        "mof_energy_grid_raspa",
        "CH4 on carbon 32 A cell, 10x10x10",
        "L2",
        "RASPA 2.0.50 MakeASCIGrid",
        "max_relative_error",
        worst_raspa,
        raspa_tolerance,
    ));
}

fn table_guest(name: &str) -> Guest {
    guests()
        .unwrap()
        .into_iter()
        .find(|guest| guest.name == name)
        .unwrap()
}
