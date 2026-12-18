//! Recorded VASP outputs and electronic structure against pymatgen and ASE
//! (Task 24.12.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::fs;
use std::io::Read;
use std::path::{Path, PathBuf};

use flate2::read::GzDecoder;
use serde_json::Value;
use xtalforge_engines::electronic::{
    ElectronicStructure, band_edge_masses, band_gap, band_structure,
};
use xtalforge_engines::parse::{parse_vasp_outcar, parse_vasp_vasprun};
use xtalforge_engines::result::{BandData, CalculationResult};
use xtalforge_testkit::ReferenceFile;

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn read_text(repository: &Path, relative: &str) -> String {
    let path = repository.join(relative);
    if relative.ends_with(".gz") {
        let file = fs::File::open(&path).expect("fixture file");
        let mut decoder = GzDecoder::new(file);
        let mut text = String::new();
        decoder.read_to_string(&mut text).expect("gzip text");
        text
    } else {
        fs::read_to_string(&path).expect("fixture text")
    }
}

fn arrays(value: &Value) -> &[Value] {
    value.as_array().expect("array")
}

fn matrix(value: &Value) -> Vec<Vec<f64>> {
    arrays(value)
        .iter()
        .map(|row| {
            arrays(row)
                .iter()
                .map(|entry| entry.as_f64().expect("number"))
                .collect()
        })
        .collect()
}

fn close(actual: f64, expected: f64, tolerance: f64, context: &str) {
    let scale = actual.abs().max(expected.abs()).max(1.0);
    assert!(
        (actual - expected).abs() <= tolerance * scale,
        "{context}: {actual} != {expected}"
    );
}

fn check_scalars(result: &CalculationResult, case: &Value, tolerance: f64) {
    let energy = case["energy_eV"].as_f64().expect("energy");
    close(
        *result.energies.last().expect("energy"),
        energy,
        tolerance,
        "energy",
    );
    let expected_forces = matrix(&case["forces_eV_per_A"]);
    let forces = result.forces.as_ref().expect("forces");
    assert_eq!(forces.len(), expected_forces.len(), "force row count");
    for (index, (left, right)) in forces.iter().zip(&expected_forces).enumerate() {
        for axis in 0..3 {
            close(
                left[axis],
                right[axis],
                tolerance,
                &format!("force[{index}][{axis}]"),
            );
        }
    }
    let expected_stress = matrix(&case["stress_gpa"]);
    let stress = result.stress.expect("stress");
    for row in 0..3 {
        for column in 0..3 {
            close(
                stress[row][column],
                expected_stress[row][column],
                tolerance,
                &format!("stress[{row}][{column}]"),
            );
        }
    }
    if let Some(fermi) = case["fermi_eV"].as_f64() {
        close(result.fermi.expect("fermi"), fermi, tolerance, "fermi");
    }
    let expected_magnetic = arrays(&case["magnetic_moments"])
        .iter()
        .map(|entry| entry.as_f64().expect("magnetic moment"))
        .collect::<Vec<_>>();
    assert_eq!(result.magnetic_moments.len(), expected_magnetic.len());
    for (index, (actual, expected)) in result
        .magnetic_moments
        .iter()
        .zip(&expected_magnetic)
        .enumerate()
    {
        close(
            *actual,
            *expected,
            tolerance,
            &format!("magnetization[{index}]"),
        );
    }
}

fn check_dos(result: &CalculationResult, case: &Value, tolerance: f64) {
    let expected = &case["dos"];
    let dos = result.dos.as_ref().expect("DOS");
    let expected_energies = arrays(&expected["energies"])
        .iter()
        .map(|entry| entry.as_f64().expect("energy"))
        .collect::<Vec<_>>();
    assert_eq!(
        dos.energies.len(),
        expected_energies.len(),
        "DOS grid length"
    );
    for (index, (actual, expected)) in dos.energies.iter().zip(&expected_energies).enumerate() {
        close(
            *actual,
            *expected,
            tolerance,
            &format!("DOS energy[{index}]"),
        );
    }
    let expected_total = arrays(&expected["total"])
        .iter()
        .map(|entry| entry.as_f64().expect("total"))
        .collect::<Vec<_>>();
    assert_eq!(dos.total.len(), expected_total.len(), "DOS total length");
    for (index, (actual, expected)) in dos.total.iter().zip(&expected_total).enumerate() {
        close(
            *actual,
            *expected,
            tolerance,
            &format!("DOS total[{index}]"),
        );
    }
    let expected_integrated = arrays(&expected["integrated"])
        .iter()
        .map(|entry| entry.as_f64().expect("integrated"))
        .collect::<Vec<_>>();
    assert_eq!(dos.integrated.len(), expected_integrated.len());
    for (index, (actual, expected)) in dos.integrated.iter().zip(&expected_integrated).enumerate() {
        close(
            *actual,
            *expected,
            tolerance,
            &format!("DOS integrated[{index}]"),
        );
    }
    let channels = expected["channels"].as_object().expect("channels");
    for (label, values) in channels {
        let expected_values = arrays(values)
            .iter()
            .map(|entry| entry.as_f64().expect("channel value"))
            .collect::<Vec<_>>();
        let channel = dos
            .channels
            .iter()
            .find(|channel| channel.label == *label)
            .unwrap_or_else(|| panic!("missing DOS channel {label}"));
        assert_eq!(channel.values.len(), expected_values.len());
        for (index, (actual, expected)) in channel.values.iter().zip(&expected_values).enumerate() {
            close(
                *actual,
                *expected,
                tolerance,
                &format!("DOS channel {label}[{index}]"),
            );
        }
    }
    if let Some(fermi) = expected["fermi_eV"].as_f64() {
        close(dos.fermi.expect("DOS fermi"), fermi, tolerance, "DOS fermi");
    }
}

fn reciprocal_distances(structure: &xtalforge_core::Structure, kpoints: &[[f64; 3]]) -> Vec<f64> {
    let reciprocal = structure
        .lattice()
        .reciprocal(true)
        .expect("reciprocal lattice");
    let cart = kpoints
        .iter()
        .map(|point| reciprocal.to_cart(*point))
        .collect::<Vec<_>>();
    let mut distances = vec![0.0; cart.len()];
    for index in 1..cart.len() {
        let delta = [
            cart[index][0] - cart[index - 1][0],
            cart[index][1] - cart[index - 1][1],
            cart[index][2] - cart[index - 1][2],
        ];
        distances[index] = distances[index - 1]
            + (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
    }
    distances
}

fn electronic_from_bands(
    bands: &BandData,
    structure: &xtalforge_core::Structure,
) -> ElectronicStructure {
    let band_count = bands.energies.first().map_or(0, Vec::len);
    let mut energies = vec![vec![0.0; bands.kpoints.len()]; band_count];
    let mut occupations = vec![vec![0.0; bands.kpoints.len()]; band_count];
    for (kpoint, (row, occ)) in bands.energies.iter().zip(&bands.occupations).enumerate() {
        for band in 0..band_count {
            energies[band][kpoint] = row[band];
            occupations[band][kpoint] = occ[band];
        }
    }
    let mut electronic = ElectronicStructure::new(bands.kpoints.clone(), energies)
        .with_occupations(occupations)
        .with_distances(reciprocal_distances(structure, &bands.kpoints));
    if let Some(fermi) = bands.fermi {
        electronic = electronic.with_fermi(fermi);
    }
    electronic
}

fn check_bands(
    result: &CalculationResult,
    case: &Value,
    tolerance: f64,
    mass_tolerance: f64,
    window: usize,
) {
    let expected = &case["bands"];
    let bands = result.bands.as_ref().expect("bands");
    let expected_kpoints = matrix(&expected["kpoints"]);
    assert_eq!(bands.kpoints.len(), expected_kpoints.len());
    for (index, (actual, wanted)) in bands.kpoints.iter().zip(&expected_kpoints).enumerate() {
        for axis in 0..3 {
            close(
                actual[axis],
                wanted[axis],
                tolerance,
                &format!("kpoint[{index}][{axis}]"),
            );
        }
    }
    let expected_weights = arrays(&expected["weights"])
        .iter()
        .map(|entry| entry.as_f64().expect("weight"))
        .collect::<Vec<_>>();
    assert_eq!(bands.weights.len(), expected_weights.len());
    for (index, (actual, wanted)) in bands.weights.iter().zip(&expected_weights).enumerate() {
        close(*actual, *wanted, tolerance, &format!("weight[{index}]"));
    }
    let expected_energies = arrays(&expected["energies"]);
    assert_eq!(bands.energies.len(), expected_energies.len());
    for (kpoint, (row, wanted)) in bands.energies.iter().zip(expected_energies).enumerate() {
        let wanted = arrays(wanted);
        assert_eq!(row.len(), wanted.len());
        for (band, (actual, wanted)) in row.iter().zip(wanted).enumerate() {
            close(
                *actual,
                wanted.as_f64().expect("band energy"),
                tolerance,
                &format!("band energy[{kpoint}][{band}]"),
            );
        }
    }
    let expected_occupations = arrays(&expected["occupations"]);
    assert_eq!(bands.occupations.len(), expected_occupations.len());
    for (kpoint, (row, wanted)) in bands
        .occupations
        .iter()
        .zip(expected_occupations)
        .enumerate()
    {
        let wanted = arrays(wanted);
        for (band, (actual, wanted)) in row.iter().zip(wanted).enumerate() {
            close(
                *actual,
                wanted.as_f64().expect("occupation"),
                tolerance,
                &format!("occupation[{kpoint}][{band}]"),
            );
        }
    }
    let structure = result.structure.as_ref().expect("structure");
    let electronic = electronic_from_bands(bands, structure);
    let gap = band_gap(&electronic).expect("gap");
    let expected_gap = &expected["gap"];
    close(
        gap.energy,
        expected_gap["energy"].as_f64().unwrap(),
        tolerance,
        "gap energy",
    );
    close(
        gap.direct_energy,
        expected_gap["direct_energy"].as_f64().unwrap(),
        tolerance,
        "direct gap",
    );
    assert_eq!(gap.direct, expected_gap["direct"].as_bool().unwrap());
    close(
        gap.vbm,
        expected_gap["vbm"].as_f64().unwrap(),
        tolerance,
        "VBM",
    );
    close(
        gap.cbm,
        expected_gap["cbm"].as_f64().unwrap(),
        tolerance,
        "CBM",
    );
    assert_eq!(
        gap.vbm_kpoint,
        expected_gap["vbm_kpoint"].as_u64().unwrap() as usize
    );
    assert_eq!(
        gap.cbm_kpoint,
        expected_gap["cbm_kpoint"].as_u64().unwrap() as usize
    );
    let spectrum = band_structure(&electronic).expect("band structure");
    let masses = band_edge_masses(&spectrum, window).expect("masses");
    for (actual, key) in masses.iter().zip(["electron", "hole"]) {
        let expected_mass = &expected["effective_masses"][key];
        close(
            actual.mass,
            expected_mass["mass"].as_f64().unwrap(),
            mass_tolerance,
            key,
        );
        close(
            actual.curvature,
            expected_mass["curvature"].as_f64().unwrap(),
            mass_tolerance,
            &format!("{key} curvature"),
        );
        close(
            actual.energy,
            expected_mass["energy"].as_f64().unwrap(),
            tolerance,
            &format!("{key} edge energy"),
        );
        assert_eq!(
            actual.points,
            expected_mass["points"].as_u64().unwrap() as usize
        );
    }
}

#[test]
fn recorded_vasp_outputs_match_pymatgen_and_ase() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/engine_outputs.json"))
            .expect("fixture");
    reference.verify_inputs(&repository).expect("digests");
    let tolerance = reference.tolerance("relative").expect("relative");
    let mass_tolerance = reference.tolerance("mass_relative").expect("mass");
    assert_eq!(reference.cases.len(), 4);
    let mut checked = 0usize;
    for case in &reference.cases {
        let text = read_text(&repository, case["file"].as_str().expect("file"));
        let kind = case["kind"].as_str().expect("kind");
        let result = match kind {
            "outcar" => parse_vasp_outcar(&text).expect("OUTCAR"),
            "vasprun" => parse_vasp_vasprun(&text).expect("vasprun"),
            other => panic!("unknown output kind {other}"),
        };
        check_scalars(&result, case, tolerance);
        if kind == "vasprun" {
            check_dos(&result, case, tolerance);
        }
        if kind == "vasprun" && !case["bands"].is_null() {
            let window = case["bands"]["effective_masses"]["window"]
                .as_u64()
                .unwrap() as usize;
            check_bands(&result, case, tolerance, mass_tolerance, window);
        }
        checked += 1;
    }
    assert_eq!(checked, 4);
}
