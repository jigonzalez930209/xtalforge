//! Hydrogen placement against RDKit (Task 24.7.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_build::{HydrogenOptions, add_hydrogens};
use xtalforge_core::{Site, Structure, StructureBuilder};
use xtalforge_ff::{OptimizeOptions, RelaxMode, UffCalculator, fire};
use xtalforge_io::read_sdf;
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
    ReferenceFile::load(repository.join("tests/reference/materials/hydrogens_rdkit.json")).unwrap()
}

fn read_heavy(case: &serde_json::Value) -> Structure {
    read_sdf(case["sdf"].as_str().unwrap()).unwrap()
}

fn shifted_hydrogens(heavy: &Structure, case: &serde_json::Value) -> Vec<[f64; 3]> {
    let heavy_cart = heavy.cart_sites();
    let reference = case["heavy_positions"].as_array().unwrap();
    let mut shift = [0.0; 3];
    for (index, point) in reference.iter().enumerate() {
        for axis in 0..3 {
            shift[axis] += heavy_cart[index][axis] - point[axis].as_f64().unwrap();
        }
    }
    for value in &mut shift {
        *value /= reference.len() as f64;
    }
    case["hydrogen_positions"]
        .as_array()
        .unwrap()
        .iter()
        .map(|point| {
            [
                point[0].as_f64().unwrap() + shift[0],
                point[1].as_f64().unwrap() + shift[1],
                point[2].as_f64().unwrap() + shift[2],
            ]
        })
        .collect()
}

fn reference_structure(heavy: &Structure, case: &serde_json::Value) -> Structure {
    let lattice = *heavy.lattice();
    let mut builder = StructureBuilder::new("reference", lattice);
    for site in heavy.sites() {
        builder = builder.site(site.clone());
    }
    for bond in heavy.explicit_bonds() {
        builder = builder.explicit_bond(*bond);
    }
    for bond in heavy.topology_bonds() {
        builder = builder.topology_bond(*bond);
    }
    for (index, point) in shifted_hydrogens(heavy, case).iter().enumerate() {
        builder = builder
            .site(Site::new(format!("Href{}", index + 1), "H", lattice.to_frac(*point)).unwrap());
    }
    builder.build().unwrap()
}

fn relax(
    calculator: &UffCalculator,
    structure: &Structure,
    heavy_count: usize,
) -> xtalforge_ff::OptimizationResult {
    fire(
        calculator,
        structure,
        &OptimizeOptions {
            max_steps: 1000,
            force_tolerance: 0.02,
            energy_tolerance: 1e-10,
            cell: false,
            fixed_atoms: (0..heavy_count).collect(),
            mode: RelaxMode::P1,
            max_step: 0.1,
            ..OptimizeOptions::default()
        },
    )
    .unwrap()
}

fn hydrogen_bonds(structure: &Structure, heavy_count: usize) -> Vec<f64> {
    let cart = structure.cart_sites();
    let mut lengths = Vec::new();
    for hydrogen in cart.iter().skip(heavy_count) {
        let nearest = cart
            .iter()
            .take(heavy_count)
            .map(|heavy| {
                let delta = [
                    hydrogen[0] - heavy[0],
                    hydrogen[1] - heavy[1],
                    hydrogen[2] - heavy[2],
                ];
                (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt()
            })
            .fold(f64::INFINITY, f64::min);
        lengths.push(nearest);
    }
    lengths.sort_by(f64::total_cmp);
    lengths
}

#[test]
fn hydrogen_counts_and_relaxed_geometry_match_rdkit() {
    let reference = fixture();
    let bond_tolerance = reference.tolerance("bond_angstrom").unwrap();
    let position_tolerance = reference.tolerance("position_angstrom").unwrap();
    let calculator = UffCalculator::with_defaults().unwrap();
    let mut worst_bond = 0.0_f64;
    let mut worst_position = 0.0_f64;
    let mut planar_cases = 0_usize;
    for case in &reference.cases {
        let heavy = read_heavy(case);
        let heavy_count = case["heavy_count"].as_u64().unwrap() as usize;
        let hydrogen_count = case["hydrogen_count"].as_u64().unwrap() as usize;
        let filled = add_hydrogens(&heavy, &HydrogenOptions::default()).unwrap();
        assert_eq!(
            filled.sites().len(),
            heavy_count + hydrogen_count,
            "{}: count",
            case["name"]
        );
        assert_eq!(
            filled
                .sites()
                .iter()
                .filter(|site| site.element() == "H")
                .count(),
            hydrogen_count,
            "{}: hydrogen count",
            case["name"]
        );
        if case["limited"].as_bool().unwrap() {
            continue;
        }
        let expected = reference_structure(&heavy, case);
        let ours = relax(&calculator, &filled, heavy_count);
        let theirs = relax(&calculator, &expected, heavy_count);
        let _ = (ours.energy, theirs.energy);
        let ours_bonds = hydrogen_bonds(&ours.structure, heavy_count);
        let theirs_bonds = hydrogen_bonds(&theirs.structure, heavy_count);
        assert_eq!(ours_bonds.len(), theirs_bonds.len());
        for (actual, expected) in ours_bonds.iter().zip(&theirs_bonds) {
            let error = (actual - expected).abs();
            worst_bond = worst_bond.max(error);
            assert!(
                error <= bond_tolerance,
                "{}: X-H {actual} vs {expected}",
                case["name"]
            );
        }
        if case["planar"].as_bool().unwrap() {
            planar_cases += 1;
            let lattice = *ours.structure.lattice();
            let ours_cart = ours.structure.cart_sites();
            let theirs_cart = theirs.structure.cart_sites();
            for index in heavy_count..ours_cart.len() {
                let delta = [
                    ours_cart[index][0] - theirs_cart[index][0],
                    ours_cart[index][1] - theirs_cart[index][1],
                    ours_cart[index][2] - theirs_cart[index][2],
                ];
                let mut frac = lattice.to_frac(delta);
                for value in &mut frac {
                    *value -= value.round();
                }
                let delta = lattice.to_cart(frac);
                let error =
                    (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
                worst_position = worst_position.max(error);
                assert!(
                    error <= position_tolerance,
                    "{}: hydrogen {index} position error {error}",
                    case["name"]
                );
            }
        }
    }
    assert!(planar_cases >= 3);
    let _ = record(Measurement::new(
        "add_hydrogens",
        "14 RDKit molecules",
        "L2",
        "RDKit 2026.9.3 AddHs",
        "max_xh_bond_error_angstrom",
        worst_bond,
        bond_tolerance,
    ));
    let _ = record(Measurement::new(
        "add_hydrogens",
        "planar RDKit molecules",
        "L2",
        "RDKit 2026.9.3 AddHs",
        "max_hydrogen_position_error_angstrom",
        worst_position,
        position_tolerance,
    ));
}
