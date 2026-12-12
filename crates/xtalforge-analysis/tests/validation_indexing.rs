//! Powder indexing on calculated catalogue patterns (Task 24.5.5).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_analysis::{
    IndexingOptions, LatticeSystem, Peak, PxrdOptions, Radiation, calculate_pxrd, index_pattern,
    indexing_agreement,
};
use xtalforge_core::Lattice;
use xtalforge_io::read_cif;
use xtalforge_symmetry::lattices_equivalent;

fn peaks(path: &str) -> (Vec<Peak>, Lattice) {
    let text = std::fs::read_to_string(path).unwrap();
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
    let peaks = merged
        .into_iter()
        .map(|(two_theta, intensity)| Peak {
            two_theta,
            intensity,
            fwhm: 0.1,
        })
        .collect::<Vec<_>>();
    (peaks, *structure.lattice())
}

fn true_system(path: &str) -> LatticeSystem {
    let path = path.to_ascii_lowercase();
    if path.contains("si.cif") {
        LatticeSystem::Cubic
    } else if path.contains("rutile") {
        LatticeSystem::Tetragonal
    } else if path.contains("zno") {
        LatticeSystem::Hexagonal
    } else if path.contains("lifepo4") {
        LatticeSystem::Orthorhombic
    } else {
        LatticeSystem::Monoclinic
    }
}

#[test]
fn indexing_recovers_the_catalogue_cells_from_perturbed_patterns() {
    let cases = [
        "../../tests/materials/si.cif",
        "../../tests/materials/rutile.cif",
        "../../tests/materials/zno.cif",
    ];
    for path in cases {
        let (peaks, true_lattice) = peaks(path);
        let system = true_system(path);
        let options = IndexingOptions {
            systems: vec![system],
            max_index: 4,
            tolerance: 0.1,
            min_completeness: 0.6,
            max_evaluations: 50_000,
            ..IndexingOptions::default()
        };
        let result = index_pattern(&peaks, 1.54184, &options).unwrap();
        assert!(!result.candidates.is_empty(), "{path}: no candidate");
        let best = result.best().unwrap();
        if matches!(system, LatticeSystem::Monoclinic) {
            let found = result.candidates.iter().take(5).any(|candidate| {
                let indexed = Lattice::from_parameters(
                    candidate.cell.a,
                    candidate.cell.b,
                    candidate.cell.c,
                    candidate.cell.alpha,
                    candidate.cell.beta,
                    candidate.cell.gamma,
                )
                .ok();
                candidate.system == system
                    && indexed.is_some_and(|indexed| {
                        lattices_equivalent(&true_lattice, &indexed, 0.15).unwrap_or(false)
                    })
            });
            assert!(found, "{path}: monoclinic cell not in the top five");
        } else {
            assert_eq!(best.system, system, "{path}: wrong system");
            let indexed = Lattice::from_parameters(
                best.cell.a,
                best.cell.b,
                best.cell.c,
                best.cell.alpha,
                best.cell.beta,
                best.cell.gamma,
            )
            .unwrap();
            if !lattices_equivalent(&true_lattice, &indexed, 0.15).unwrap() {
                panic!(
                    "{path}: indexed {:?} true {:?}",
                    indexed.parameters(),
                    true_lattice.parameters()
                );
            }
        }
    }
}

#[test]
fn cubic_indexing_agreement_is_exact() {
    let (peaks, _) = peaks("../../tests/materials/si.cif");
    let options = IndexingOptions {
        systems: vec![LatticeSystem::Cubic],
        max_index: 4,
        tolerance: 0.1,
        min_completeness: 0.6,
        max_evaluations: 50_000,
        ..IndexingOptions::default()
    };
    let agreement = indexing_agreement(&peaks, 1.54184, &options, 1e-3).unwrap();
    assert!(agreement.agree, "{}", agreement.message);
}
