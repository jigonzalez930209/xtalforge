//! Charge-model comparisons against Open Babel, dftd4 and the authors' EQeq
//! program (Task 24.7.9).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
use xtalforge_ff::{ChargeOptions, eeq_charges, eqeq_charges, qeq_charges};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn fixture() -> ReferenceFile {
    ReferenceFile::load(root().join("tests/reference/materials/charges.json")).unwrap()
}

fn read_molecule(relative: &str, cell: f64) -> Structure {
    let text = std::fs::read_to_string(root().join(relative)).unwrap();
    let mut lines = text.lines();
    let count = lines.next().unwrap().trim().parse::<usize>().unwrap();
    let _comment = lines.next();
    let lattice = Lattice::cubic(cell).unwrap();
    let mut builder = StructureBuilder::new("molecule", lattice);
    for (index, line) in lines.take(count).enumerate() {
        let fields = line.split_whitespace().collect::<Vec<_>>();
        let element = fields[0];
        let cart = [
            fields[1].parse::<f64>().unwrap() + cell * 0.5,
            fields[2].parse::<f64>().unwrap() + cell * 0.5,
            fields[3].parse::<f64>().unwrap() + cell * 0.5,
        ];
        let frac = lattice.to_frac(cart);
        builder = builder.site(Site::new(format!("{element}{index}"), element, frac).unwrap());
    }
    builder.build().unwrap()
}

fn max_error(actual: &[f64], expected: &[f64]) -> f64 {
    assert_eq!(actual.len(), expected.len());
    actual
        .iter()
        .zip(expected)
        .map(|(left, right)| (left - right).abs())
        .fold(0.0_f64, f64::max)
}

fn mean_absolute_error(actual: &[f64], expected: &[f64]) -> f64 {
    assert_eq!(actual.len(), expected.len());
    actual
        .iter()
        .zip(expected)
        .map(|(left, right)| (left - right).abs())
        .sum::<f64>()
        / actual.len() as f64
}

fn cases<'a>(reference: &'a ReferenceFile, name: &str) -> &'a serde_json::Value {
    reference
        .cases
        .iter()
        .find(|case| case["name"].as_str() == Some(name))
        .unwrap()
}

#[test]
fn qeq_matches_open_babel_on_molecules() {
    let repository = root();
    let reference = fixture();
    reference.verify_inputs(&repository).unwrap();
    let tolerance = reference.tolerance("qeq_absolute_e").unwrap();
    let mut worst = 0.0_f64;
    for molecule in cases(&reference, "openbabel_qeq")["molecules"]
        .as_array()
        .unwrap()
    {
        let name = molecule["name"].as_str().unwrap();
        let structure = read_molecule(molecule["file"].as_str().unwrap(), 60.0);
        let charges = qeq_charges(&structure, &ChargeOptions::default()).unwrap();
        let expected = molecule["charges"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect::<Vec<_>>();
        let error = max_error(&charges.per_atom, &expected);
        worst = worst.max(error);
        assert!(error <= tolerance, "{name}: QEq error {error}");
    }
    let _ = record(Measurement::new(
        "qeq_openbabel",
        "water, ammonia, methane, H2O2 and benzene",
        "L2",
        "Open Babel 3.1.1.23 QEq (charge-transfer sign negated)",
        "max_absolute_charge_error_e",
        worst,
        tolerance,
    ));
}

#[test]
fn eeq_matches_dftd4_on_molecules() {
    let reference = fixture();
    let tolerance = reference.tolerance("eeq_absolute_e").unwrap();
    let mut worst = 0.0_f64;
    for molecule in cases(&reference, "dftd4_eeq")["molecules"]
        .as_array()
        .unwrap()
    {
        let name = molecule["name"].as_str().unwrap();
        let cell = molecule["cell"].as_f64().unwrap();
        let structure = read_molecule(molecule["file"].as_str().unwrap(), cell);
        let charges = eeq_charges(&structure, &ChargeOptions::default()).unwrap();
        let expected = molecule["charges"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect::<Vec<_>>();
        let error = max_error(&charges.per_atom, &expected);
        worst = worst.max(error);
        assert!(error <= tolerance, "{name}: EEQ error {error}");
    }
    let _ = record(Measurement::new(
        "eeq_dftd4",
        "water, ammonia, methane, H2O2 and benzene",
        "L2",
        "dftd4 3.6.0 periodic EEQ2019",
        "max_absolute_charge_error_e",
        worst,
        tolerance,
    ));
}

#[test]
fn eqeq_matches_authors_program_on_core_mof_subset() {
    let repository = root();
    let reference = fixture();
    let tolerance = reference.tolerance("eqeq_absolute_e").unwrap();
    let mut worst = 0.0_f64;
    let mut qeq_ddec = 0.0_f64;
    let mut eqeq_ddec = 0.0_f64;
    let mut frameworks = 0usize;
    for entry in cases(&reference, "eqeq_authors_core")["files"]
        .as_array()
        .unwrap()
    {
        let relative = entry["file"].as_str().unwrap();
        let text = std::fs::read_to_string(repository.join(relative)).unwrap();
        let structure = xtalforge_io::cif::read_cif(&text).unwrap();
        let expected = entry["charges"]
            .as_array()
            .unwrap()
            .iter()
            .map(|value| value.as_f64().unwrap())
            .collect::<Vec<_>>();
        let eqeq = eqeq_charges(&structure, &ChargeOptions::eqeq()).unwrap();
        let error = max_error(&eqeq.per_atom, &expected);
        worst = worst.max(error);
        assert!(error <= tolerance, "{relative}: EQeq error {error}");
        let qeq = qeq_charges(&structure, &ChargeOptions::default()).unwrap();
        let ddec = structure
            .sites()
            .iter()
            .map(|site| site.charge().unwrap_or(0.0))
            .collect::<Vec<_>>();
        assert_eq!(ddec.len(), eqeq.per_atom.len());
        assert!(ddec.iter().any(|charge| charge.abs() > 1e-6));
        qeq_ddec += mean_absolute_error(&qeq.per_atom, &ddec);
        eqeq_ddec += mean_absolute_error(&eqeq.per_atom, &ddec);
        frameworks += 1;
    }
    assert_eq!(frameworks, 18);
    println!(
        "DDEC mean absolute error over {frameworks} frameworks: QEq {:.3} e, EQeq {:.3} e",
        qeq_ddec / frameworks as f64,
        eqeq_ddec / frameworks as f64
    );
    let _ = record(Measurement::new(
        "eqeq_authors_core",
        "18 CoRE MOF 2019 frameworks",
        "L2",
        "EQeq authors' program commit 64bcfdd9c23f",
        "max_absolute_charge_error_e",
        worst,
        tolerance,
    ));
}
