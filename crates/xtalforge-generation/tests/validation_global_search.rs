//! Global-search validation (Task 24.11.6).
//!
//! Recovers the Cambridge Cluster Database LJ13 and LJ38 global minima and the
//! diamond-Si and rock-salt-NaCl prototypes with a fixed budget and seed set,
//! checks seed and thread-count determinism, and verifies that checkpointed
//! runs resume to exactly the uninterrupted final state.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::PathBuf;

use serde_json::json;
use xtalforge_core::{Error as CoreError, Structure};
use xtalforge_ff::{Calculator, Error as FfError};
use xtalforge_generation::{
    EvolutionaryOptions, PrototypeOptions, RandomSearchOptions, SearchCalculator, SearchCheckpoint,
    SearchKind, build_prototype, evolutionary_search, evolutionary_search_with, identify_prototype,
    random_search, random_search_with, run_checkpointed, run_evolutionary_chunk_with,
    run_random_chunk_with,
};
use xtalforge_symmetry::{SymmetryOptions, detect_symmetry};

const LJ13_MINIMUM: f64 = -44.326_801;
const LJ38_MINIMUM: f64 = -173.928_427;
const ENERGY_TOLERANCE: f64 = 1e-3;

/// Standard 12-6 Lennard-Jones cluster potential in reduced units.
struct LennardJones {
    cutoff: f64,
}

impl Calculator for LennardJones {
    fn name(&self) -> &'static str {
        "lj-cluster"
    }

    fn energy(&self, structure: &Structure) -> Result<f64, FfError> {
        Ok(self.energy_forces(structure)?.0)
    }

    fn energy_forces(&self, structure: &Structure) -> Result<(f64, Vec<[f64; 3]>), FfError> {
        let p1 = structure
            .p1()
            .map_err(|error: CoreError| FfError::InvalidInput(error.to_string()))?;
        let points = p1
            .atoms
            .iter()
            .map(|atom| p1.lattice.to_cart(atom.frac))
            .collect::<Vec<_>>();
        let mut energy = 0.0;
        let mut forces = vec![[0.0; 3]; points.len()];
        for first in 0..points.len() {
            for second in (first + 1)..points.len() {
                let delta = [
                    points[first][0] - points[second][0],
                    points[first][1] - points[second][1],
                    points[first][2] - points[second][2],
                ];
                let distance =
                    (delta[0] * delta[0] + delta[1] * delta[1] + delta[2] * delta[2]).sqrt();
                if distance <= 0.0 || distance >= self.cutoff {
                    continue;
                }
                let inverse = 1.0 / distance;
                let inverse6 = inverse.powi(6);
                let inverse12 = inverse6 * inverse6;
                energy += 4.0 * (inverse12 - inverse6);
                let magnitude = (48.0 * inverse12 - 24.0 * inverse6) / (distance * distance);
                for axis in 0..3 {
                    let value = magnitude * delta[axis];
                    forces[first][axis] += value;
                    forces[second][axis] -= value;
                }
            }
        }
        Ok((energy, forces))
    }
}

/// One independent P1 general position per atom; the LJ calculator ignores
/// element identity. The P1 generator reuses its flexible Wyckoff letter when
/// different element symbols are requested.
fn cluster_composition(count: usize) -> Vec<(String, u32)> {
    let symbols = [
        "H", "He", "Li", "Be", "B", "C", "N", "O", "F", "Ne", "Na", "Mg", "Al", "Si", "P", "S",
        "Cl", "Ar", "K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga",
        "Ge", "As", "Se", "Br", "Kr", "Rb", "Sr",
    ];
    symbols
        .iter()
        .take(count)
        .map(|symbol| ((*symbol).to_owned(), 1))
        .collect()
}

fn lj_search(calculator: &LennardJones) -> SearchCalculator<'_> {
    SearchCalculator {
        calculator,
        name: "lj".to_owned(),
    }
}

fn lj13_random_options() -> RandomSearchOptions {
    RandomSearchOptions {
        composition: cluster_composition(13),
        space_groups: vec![1],
        n_structures: 1,
        seed: 66,
        volume_per_atom: 12.0,
        min_distance: 1.0,
        max_attempts: 500,
        relax: true,
        relax_cell: false,
        max_steps: 4000,
        deduplicate: false,
        matcher: Default::default(),
        minimizer: Default::default(),
    }
}

fn lj13_evolutionary_options() -> EvolutionaryOptions {
    let mut options = EvolutionaryOptions::new(cluster_composition(13), vec![1], 1);
    options.population = 8;
    options.generations = 10;
    options.volume_per_atom = 12.0;
    options.min_distance = 1.0;
    options.max_attempts = 1000;
    options.max_steps = 1000;
    options.mutation_sigma = 0.05;
    options.strain_sigma = 0.001;
    options.convergence_generations = 100;
    options
}

fn lj38_evolutionary_options() -> EvolutionaryOptions {
    let mut options = EvolutionaryOptions::new(cluster_composition(38), vec![1], 66);
    options.population = 8;
    options.generations = 10;
    options.volume_per_atom = 13.0;
    options.min_distance = 0.1;
    options.max_attempts = 3000;
    options.max_steps = 600;
    options.mutation_sigma = 0.05;
    options.strain_sigma = 0.001;
    options.convergence_generations = 100;
    options
}

fn assert_cluster_energy(structure: &Structure, energy: f64, atoms: usize, target: f64) {
    assert!(
        (energy - target).abs() <= ENERGY_TOLERANCE,
        "{atoms}-atom energy {energy} is not within {ENERGY_TOLERANCE} of {target}"
    );
    let p1 = structure.p1().unwrap();
    assert_eq!(p1.atoms.len(), atoms);
    let mut minimum = f64::INFINITY;
    for (index, first) in p1.atoms.iter().enumerate() {
        for second in p1.atoms.iter().skip(index + 1) {
            minimum = minimum.min(p1.lattice.distance(first.frac, second.frac));
        }
    }
    assert!(
        minimum > 1.0,
        "cluster has an overlapping or unphysical pair at {minimum} A"
    );
}

#[test]
fn fixed_budgets_recover_lj13_and_lj38_global_minima() {
    let calculator = LennardJones { cutoff: 100.0 };
    let search = lj_search(&calculator);

    let random = random_search_with(&lj13_random_options(), &search).unwrap();
    let best = random.best().unwrap();
    assert_cluster_energy(&best.structure, best.energy_ev, 13, LJ13_MINIMUM);

    let evolved13 = evolutionary_search_with(&lj13_evolutionary_options(), &search).unwrap();
    let best13 = evolved13.best().unwrap();
    assert_cluster_energy(&best13.structure, best13.energy_ev, 13, LJ13_MINIMUM);

    let evolved38 = evolutionary_search_with(&lj38_evolutionary_options(), &search).unwrap();
    let best38 = evolved38.best().unwrap();
    assert_cluster_energy(&best38.structure, best38.energy_ev, 38, LJ38_MINIMUM);
}

#[test]
fn searches_recover_diamond_silicon_and_rock_salt() {
    let cases = [
        (
            "Si",
            vec![("Si".to_owned(), 8)],
            227,
            20.0,
            1.5,
            "A4",
            3.567,
        ),
        (
            "NaCl",
            vec![("Na".to_owned(), 4), ("Cl".to_owned(), 4)],
            225,
            22.0,
            1.2,
            "B1",
            5.64,
        ),
    ];
    for (name, composition, group, volume, min_distance, label, prototype_a) in cases {
        let random_options = RandomSearchOptions {
            composition: composition.clone(),
            space_groups: vec![group],
            n_structures: 2,
            seed: 1,
            volume_per_atom: volume,
            min_distance,
            max_attempts: 200,
            relax: true,
            relax_cell: true,
            max_steps: 200,
            deduplicate: false,
            matcher: Default::default(),
            minimizer: Default::default(),
        };
        let random = random_search(&random_options).unwrap();
        let best = random.best().unwrap();
        let random_symmetry = detect_symmetry(&best.structure, SymmetryOptions::default()).unwrap();
        assert_eq!(random_symmetry.number, group, "{name}: random symmetry");
        let a = best.structure.lattice().lengths()[0];
        let identification = identify_prototype(
            &best.structure,
            &PrototypeOptions {
                scale: a / prototype_a,
                ..PrototypeOptions::default()
            },
        )
        .unwrap();
        assert_eq!(
            identification.label.as_deref(),
            Some(label),
            "{name}: random prototype"
        );
        assert!(
            identification.rms.unwrap_or(f64::INFINITY) <= 1e-9,
            "{name}: prototype RMS {:?}",
            identification.rms
        );

        let mut evolutionary = EvolutionaryOptions::new(composition, vec![group], 2);
        evolutionary.population = 2;
        evolutionary.generations = 1;
        evolutionary.volume_per_atom = volume;
        evolutionary.min_distance = min_distance;
        evolutionary.max_attempts = 200;
        evolutionary.relax_cell = true;
        evolutionary.max_steps = 100;
        evolutionary.mutation_rate = 0.0;
        evolutionary.convergence_generations = 100;
        let evolved = evolutionary_search(&evolutionary).unwrap();
        let best_evo = evolved.best().unwrap();
        let evolved_symmetry =
            detect_symmetry(&best_evo.structure, SymmetryOptions::default()).unwrap();
        assert_eq!(evolved_symmetry.number, group, "{name}: evolved symmetry");
        let evolved_a = best_evo.structure.lattice().lengths()[0];
        let evolved_proto = identify_prototype(
            &best_evo.structure,
            &PrototypeOptions {
                scale: evolved_a / prototype_a,
                ..PrototypeOptions::default()
            },
        )
        .unwrap();
        assert_eq!(
            evolved_proto.label.as_deref(),
            Some(label),
            "{name}: evolved prototype"
        );
        assert!(
            (best_evo.energy_ev - best.energy_ev).abs() <= 1e-6,
            "{name}: evolved energy {} vs random {}",
            best_evo.energy_ev,
            best.energy_ev
        );
        // The ideal prototype at the relaxed lattice reproduces the same cell.
        let built = build_prototype(
            label,
            &PrototypeOptions {
                scale: evolved_a / prototype_a,
                ..PrototypeOptions::default()
            },
        )
        .unwrap();
        assert!(
            (built.lattice().volume().abs() - best_evo.structure.lattice().volume().abs()).abs()
                <= 1e-9
        );
    }
}

#[test]
fn identical_seeds_are_deterministic_across_threads() {
    let calculator = LennardJones { cutoff: 100.0 };
    let search = lj_search(&calculator);
    let random_options = RandomSearchOptions {
        n_structures: 2,
        ..lj13_random_options()
    };
    let baseline = random_search_with(&random_options, &search).unwrap();
    let reports: Vec<_> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..4)
            .map(|_| {
                scope.spawn(|| {
                    let calculator = LennardJones { cutoff: 100.0 };
                    let search = lj_search(&calculator);
                    random_search_with(&random_options, &search).unwrap()
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|handle| handle.join().unwrap())
            .collect()
    });
    for report in &reports {
        assert_eq!(report, &baseline);
    }

    let mut evo_options = lj13_evolutionary_options();
    evo_options.population = 4;
    evo_options.generations = 3;
    evo_options.max_steps = 500;
    let evo_baseline = evolutionary_search_with(&evo_options, &search).unwrap();
    let evo_reports: Vec<_> = std::thread::scope(|scope| {
        let handles: Vec<_> = (0..4)
            .map(|_| {
                scope.spawn(|| {
                    let calculator = LennardJones { cutoff: 100.0 };
                    let search = lj_search(&calculator);
                    evolutionary_search_with(&evo_options, &search).unwrap()
                })
            })
            .collect();
        handles
            .into_iter()
            .map(|handle| handle.join().unwrap())
            .collect()
    });
    for report in &evo_reports {
        assert_eq!(report, &evo_baseline);
    }
}

fn temporary_checkpoint(name: &str) -> PathBuf {
    let directory =
        std::env::temp_dir().join(format!("xtalforge-search-{}-{name}", std::process::id()));
    let _ = std::fs::remove_dir_all(&directory);
    std::fs::create_dir_all(&directory).unwrap();
    directory.join("checkpoint.json")
}

#[test]
fn checkpoints_resume_to_the_uninterrupted_final_state() {
    let calculator = LennardJones { cutoff: 100.0 };
    let search = lj_search(&calculator);

    let random_options = RandomSearchOptions {
        n_structures: 2,
        ..lj13_random_options()
    };
    let random_expected = random_search_with(&random_options, &search).unwrap();
    let mut random_checkpoint = SearchCheckpoint::new(
        SearchKind::Random,
        serde_json::to_value(&random_options).unwrap(),
        2,
    );
    let first = run_random_chunk_with(&mut random_checkpoint, 1, &search).unwrap();
    assert!(!first.complete);
    assert_eq!(first.checkpoint.completed, 1);
    let serialized = first.checkpoint.to_json().unwrap();
    let mut resumed = SearchCheckpoint::from_json(&serialized).unwrap();
    let second = run_random_chunk_with(&mut resumed, 1, &search).unwrap();
    assert!(second.complete);
    assert_eq!(second.checkpoint.completed, 2);
    assert_eq!(second.checkpoint.hits, random_expected.hits);

    let evo_options = lj13_evolutionary_options();
    let evo_expected = evolutionary_search_with(&evo_options, &search).unwrap();
    let mut evo_checkpoint = SearchCheckpoint::new(
        SearchKind::Evolutionary,
        serde_json::to_value(&evo_options).unwrap(),
        evo_options.generations,
    );
    let first = run_evolutionary_chunk_with(&mut evo_checkpoint, 4, &search).unwrap();
    assert!(!first.complete);
    assert_eq!(first.checkpoint.completed, 4);
    let serialized = first.checkpoint.to_json().unwrap();
    let mut resumed = SearchCheckpoint::from_json(&serialized).unwrap();
    let second = run_evolutionary_chunk_with(&mut resumed, 6, &search).unwrap();
    assert!(second.complete);
    assert_eq!(second.checkpoint.completed, evo_options.generations);
    assert_eq!(second.checkpoint.hits, evo_expected.hits);
}

#[test]
fn workflow_files_resume_to_the_same_final_hits() {
    let random_path = temporary_checkpoint("random");
    let random_options = json!({
        "composition": [["Na", 4], ["Cl", 4]],
        "space_groups": [225],
        "n_structures": 2,
        "seed": 40,
        "volume_per_atom": 22.0,
        "min_distance": 1.2,
        "max_attempts": 32,
        "relax": false,
        "relax_cell": false,
        "max_steps": 10,
        "deduplicate": false,
        "matcher": {
            "ltol": 0.2,
            "stol": 0.3,
            "angle_tol": 5.0,
            "comparator": "exact",
            "allow_supercell": true
        },
        "minimizer": "fire"
    });
    let parsed: RandomSearchOptions = serde_json::from_value(random_options.clone()).unwrap();
    let random_expected = random_search(&parsed).unwrap();
    let first = run_checkpointed(
        SearchKind::Random,
        random_options.clone(),
        2,
        &random_path,
        1,
    )
    .unwrap();
    assert!(!first.complete);
    let second = run_checkpointed(SearchKind::Random, random_options, 2, &random_path, 1).unwrap();
    assert!(second.complete);
    assert_eq!(second.checkpoint.hits, random_expected.hits);

    let evolutionary_path = temporary_checkpoint("evolutionary");
    let mut evolutionary = EvolutionaryOptions::new(
        vec![("Na".to_owned(), 4), ("Cl".to_owned(), 4)],
        vec![225],
        5,
    );
    evolutionary.population = 2;
    evolutionary.generations = 2;
    evolutionary.max_steps = 3;
    evolutionary.convergence_generations = 100;
    let evolutionary_json = serde_json::to_value(&evolutionary).unwrap();
    let expected = evolutionary_search(&evolutionary).unwrap();
    let first = run_checkpointed(
        SearchKind::Evolutionary,
        evolutionary_json.clone(),
        2,
        &evolutionary_path,
        1,
    )
    .unwrap();
    assert!(!first.complete);
    let second = run_checkpointed(
        SearchKind::Evolutionary,
        evolutionary_json,
        2,
        &evolutionary_path,
        1,
    )
    .unwrap();
    assert!(second.complete);
    assert_eq!(second.checkpoint.hits, expected.hits);
    let _ = std::fs::remove_dir_all(random_path.parent().unwrap());
    let _ = std::fs::remove_dir_all(evolutionary_path.parent().unwrap());
}
