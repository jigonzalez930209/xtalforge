//! Robust indexing of orthorhombic and monoclinic patterns (Task 24.5.13).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};

use xtalforge_analysis::{
    IndexingOptions, LatticeSystem, Peak, PxrdOptions, Radiation, calculate_pxrd, index_pattern,
};
use xtalforge_core::Lattice;
use xtalforge_io::read_cif;
use xtalforge_symmetry::lattices_equivalent;
use xtalforge_testkit::{Measurement, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn peaks(path: &str, drop: bool, impurities: bool) -> (Vec<Peak>, Lattice) {
    let repository = root();
    let text = std::fs::read_to_string(repository.join(path)).unwrap();
    let structure = read_cif(&text).unwrap();
    let pattern = calculate_pxrd(
        &structure,
        &PxrdOptions {
            radiation: Radiation::CuKa,
            two_theta_range: [5.0, 90.0],
            step: 0.02,
            fwhm: 0.1,
        },
    )
    .unwrap();
    let maximum = pattern
        .reflections
        .iter()
        .map(|reflection| reflection.intensity)
        .fold(0.0_f64, f64::max);
    let mut merged: Vec<(f64, f64)> = Vec::new();
    for reflection in &pattern.reflections {
        if reflection.intensity < 0.005 * maximum {
            continue;
        }
        match merged.last_mut() {
            Some((position, total)) if (reflection.two_theta - *position).abs() < 1e-6 => {
                *total += reflection.intensity;
            }
            _ => merged.push((reflection.two_theta, reflection.intensity)),
        }
    }
    let mut values: Vec<Peak> = merged
        .into_iter()
        .enumerate()
        .filter(|(index, _)| !drop || index % 8 != 3)
        .map(|(_, (two_theta, intensity))| Peak {
            two_theta,
            intensity,
            fwhm: 0.1,
        })
        .collect();
    if impurities {
        for two_theta in [8.123, 14.987, 39.789] {
            values.push(Peak {
                two_theta,
                intensity: 50.0,
                fwhm: 0.1,
            });
        }
        values.sort_by(|first, second| first.two_theta.total_cmp(&second.two_theta));
    }
    (values, *structure.lattice())
}

fn lattice(candidate: &xtalforge_analysis::IndexedCell) -> Lattice {
    Lattice::from_parameters(
        candidate.cell.a,
        candidate.cell.b,
        candidate.cell.c,
        candidate.cell.alpha,
        candidate.cell.beta,
        candidate.cell.gamma,
    )
    .unwrap()
}

fn rank_equivalent(candidates: &[xtalforge_analysis::IndexedCell], truth: &Lattice) -> usize {
    candidates
        .iter()
        .position(|candidate| {
            lattices_equivalent(truth, &lattice(candidate), 0.15).unwrap_or(false)
        })
        .unwrap_or(candidates.len())
}

#[test]
fn lifepo4_and_gypsum_survive_drops_and_impurities() {
    let cases = [
        (
            "tests/materials/lifepo4.cif",
            LatticeSystem::Orthorhombic,
            "LiFePO4",
        ),
        (
            "tests/materials/gypsum.cif",
            LatticeSystem::Monoclinic,
            "gypsum",
        ),
    ];
    for (path, system, name) in cases {
        for (label, drop, impurities) in [
            ("exact", false, false),
            ("dropped", true, false),
            ("dropped+impure", true, true),
        ] {
            let (values, truth) = peaks(path, drop, impurities);
            let options = IndexingOptions {
                systems: vec![system],
                max_index: 4,
                tolerance: 0.1,
                min_completeness: 0.8,
                max_evaluations: 20_000,
                ..IndexingOptions::default()
            };
            let result = index_pattern(&values, 1.54184, &options).unwrap();
            let rank = rank_equivalent(&result.candidates, &truth);
            assert!(
                rank < 5,
                "{name} ({label}): true lattice ranked {rank} outside the top five; top {:?}",
                result
                    .candidates
                    .iter()
                    .take(5)
                    .map(|candidate| candidate.cell)
                    .collect::<Vec<_>>()
            );
            let _ = record(Measurement::new(
                "powder_index",
                format!("{name} {label} ({} peaks)", values.len()),
                "L2",
                "calculated Cu K-alpha pattern with drops/impurities",
                "true_cell_rank",
                rank as f64,
                4.0,
            ));
        }
    }
}

#[test]
fn subcell_does_not_hide_the_hexagonal_zno_cell() {
    let (values, truth) = peaks("tests/materials/zno.cif", false, false);
    let options = IndexingOptions {
        systems: vec![LatticeSystem::Hexagonal],
        max_index: 4,
        tolerance: 0.1,
        min_completeness: 0.6,
        max_evaluations: 50_000,
        ..IndexingOptions::default()
    };
    let result = index_pattern(&values, 1.54184, &options).unwrap();
    let rank = rank_equivalent(&result.candidates, &truth);
    assert_eq!(rank, 0, "ZnO true cell is not the top hexagonal cell");
    let best = result.best().unwrap();
    assert!((best.completeness - 1.0).abs() < 1e-9, "ZnO completeness");
    let _ = record(Measurement::new(
        "powder_index",
        "ZnO subcell ranking",
        "L2",
        "subcell/supercell ambiguity on hexagonal ZnO",
        "true_cell_rank",
        rank as f64,
        0.0,
    ));
}
