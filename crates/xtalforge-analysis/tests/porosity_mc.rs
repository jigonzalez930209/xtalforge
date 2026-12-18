//! Monte-Carlo ASA, AV and POAV tests (Task 23.2.4).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::f64::consts::PI;

use xtalforge_analysis::{MonteCarloPorosityOptions, monte_carlo_porosity, porosity_report};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};

const GRAMS_PER_AMU: f64 = 1.660_539_066_60e-24;

fn radii(entries: &[(&str, f64)]) -> BTreeMap<String, f64> {
    entries
        .iter()
        .map(|(element, radius)| ((*element).to_owned(), *radius))
        .collect()
}

fn one_atom(lattice: Lattice, element: &str) -> Structure {
    StructureBuilder::new("one", lattice)
        .site(Site::new("A1", element, [0.5, 0.5, 0.5]).unwrap())
        .build()
        .unwrap()
}

#[test]
fn single_atom_surface_area_is_exact_with_isolated_sphere() {
    let structure = one_atom(Lattice::cubic(30.0).unwrap(), "C");
    let options = MonteCarloPorosityOptions {
        probe_radius: 0.5,
        surface_samples_per_atom: 1000,
        volume_samples: 100,
        seed: 3,
    };
    let result = monte_carlo_porosity(&structure, &radii(&[("C", 1.0)]), &options).unwrap();
    let expected = 4.0 * PI * 1.5_f64.powi(2);
    assert!((result.accessible_surface_area - expected).abs() < 1.0e-9);
    assert!(result.accessible_volume > 0.0);
    assert!(result.probe_occupiable_volume >= result.accessible_volume);
}

#[test]
fn general_lattice_uses_the_exact_periodic_distance() {
    let lattice = Lattice::from_parameters(12.0, 13.0, 14.0, 71.0, 83.0, 109.0).unwrap();
    let structure = one_atom(lattice, "C");
    let options = MonteCarloPorosityOptions {
        probe_radius: 0.5,
        surface_samples_per_atom: 300,
        volume_samples: 100,
        seed: 4,
    };
    let result = monte_carlo_porosity(&structure, &radii(&[("C", 0.5)]), &options).unwrap();
    let expected = 4.0 * PI;
    assert!((result.accessible_surface_area - expected).abs() < 1.0e-9);
    let cell_volume = lattice.volume();
    assert!(
        result.accessible_volume > 0.0 && result.accessible_volume <= cell_volume,
        "{result:?} cell {cell_volume}"
    );
    assert!(result.probe_occupiable_volume >= result.accessible_volume);
}

#[test]
fn one_atom_cell_matches_the_analytic_void_and_pov_limits() {
    let structure = one_atom(Lattice::cubic(10.0).unwrap(), "C");
    let options = MonteCarloPorosityOptions {
        probe_radius: 0.5,
        surface_samples_per_atom: 100,
        volume_samples: 20_000,
        seed: 5,
    };
    let result = monte_carlo_porosity(&structure, &radii(&[("C", 1.0)]), &options).unwrap();
    let accessible_expected = 1000.0 - 4.0 / 3.0 * PI * 1.5_f64.powi(3);
    let occupiable_expected = 1000.0 - 4.0 / 3.0 * PI;
    assert!((result.accessible_volume - accessible_expected).abs() < 8.0);
    assert!(
        (result.probe_occupiable_volume - occupiable_expected).abs() < 8.0,
        "POAV {} vs {occupiable_expected}",
        result.probe_occupiable_volume
    );
    assert!(result.probe_occupiable_volume > result.accessible_volume);
}

#[test]
fn deterministic_for_a_seed_and_varies_with_the_seed() {
    let lattice = Lattice::cubic(12.0).unwrap();
    let structure = StructureBuilder::new("pair", lattice)
        .site(Site::new("C1", "C", [0.25, 0.5, 0.5]).unwrap())
        .site(Site::new("C2", "C", [0.75, 0.5, 0.5]).unwrap())
        .build()
        .unwrap();
    let table = radii(&[("C", 1.0)]);
    let first = MonteCarloPorosityOptions {
        probe_radius: 0.5,
        surface_samples_per_atom: 200,
        volume_samples: 5_000,
        seed: 1,
    };
    let second = MonteCarloPorosityOptions {
        seed: 2,
        ..first.clone()
    };
    let a = monte_carlo_porosity(&structure, &table, &first).unwrap();
    let b = monte_carlo_porosity(&structure, &table, &first).unwrap();
    let c = monte_carlo_porosity(&structure, &table, &second).unwrap();
    assert_eq!(a, b);
    assert_ne!(a.accessible_volume.to_bits(), c.accessible_volume.to_bits());
}

#[test]
fn report_fields_match_the_standalone_function_and_mass_units() {
    let structure = one_atom(Lattice::cubic(12.0).unwrap(), "C");
    let table = radii(&[("C", 1.0)]);
    let options = MonteCarloPorosityOptions::default();
    let standalone = monte_carlo_porosity(&structure, &table, &options).unwrap();
    let report = porosity_report(&structure, &table, 1.0, options.probe_radius).unwrap();
    assert_eq!(
        report.mc_accessible_surface_area,
        standalone.accessible_surface_area
    );
    assert_eq!(report.mc_accessible_volume, standalone.accessible_volume);
    assert_eq!(
        report.mc_probe_occupiable_volume,
        standalone.probe_occupiable_volume
    );
    assert_eq!(report.zeo_channel_dimension, standalone.channel_dimension);
    let mass = structure.cell_mass().unwrap();
    let grams = mass * GRAMS_PER_AMU;
    let expected_asa = standalone.accessible_surface_area * 1.0e-20 / grams;
    let expected_pov = standalone.probe_occupiable_volume * 1.0e-24 / grams;
    assert!((report.mc_asa_per_mass - expected_asa).abs() < 1.0e-12 * expected_asa);
    assert!((report.mc_pov_per_mass - expected_pov).abs() < 1.0e-12 * expected_pov);
    assert!(report.mc_probe_occupiable_volume >= report.mc_accessible_volume);
}

fn pocket_shell() -> Structure {
    let lateral = 5.5_f64;
    let values: Vec<f64> = (0..=4)
        .map(|index| -lateral + 2.0 * lateral * index as f64 / 4.0)
        .collect();
    let mut builder = StructureBuilder::new("pocket-shell", Lattice::cubic(20.0).unwrap());
    let mut count = 0usize;
    for &x in &values {
        for &y in &values {
            for &z in &values {
                if x.abs() < lateral && y.abs() < lateral && z.abs() < lateral {
                    continue;
                }
                let frac = [0.5 + x / 20.0, 0.5 + y / 20.0, 0.5 + z / 20.0];
                builder = builder.site(Site::new(format!("C{count}"), "C", frac).unwrap());
                count += 1;
            }
        }
    }
    builder.build().unwrap()
}

#[test]
fn pocket_shell_excludes_isolated_cavity_and_reports_channels() {
    let structure = pocket_shell();
    assert_eq!(structure.sites().len(), 98);
    let options = MonteCarloPorosityOptions::default();
    let result = monte_carlo_porosity(&structure, &radii(&[("C", 1.7)]), &options).unwrap();
    println!(
        "pocket shell: ASA {:.3} AV {:.3} POAV {:.3} channels {}",
        result.accessible_surface_area,
        result.accessible_volume,
        result.probe_occupiable_volume,
        result.channel_dimension
    );
    assert_eq!(result.channel_dimension, 3);
    assert!(
        result.accessible_volume < 0.49 * 8000.0,
        "the isolated cavity must not count as accessible volume: {}",
        result.accessible_volume
    );
    assert!(
        result.probe_occupiable_volume < 0.70 * 8000.0,
        "the isolated cavity must not count as probe-occupiable volume: {}",
        result.probe_occupiable_volume
    );
}

#[test]
fn invalid_options_and_structures_are_rejected() {
    let structure = one_atom(Lattice::cubic(10.0).unwrap(), "C");
    let table = radii(&[("C", 1.0)]);
    let base = MonteCarloPorosityOptions {
        volume_samples: 10,
        surface_samples_per_atom: 10,
        ..Default::default()
    };
    for probe in [-0.1, f64::NAN, f64::INFINITY] {
        let options = MonteCarloPorosityOptions {
            probe_radius: probe,
            ..base.clone()
        };
        let error = monte_carlo_porosity(&structure, &table, &options).unwrap_err();
        assert_eq!(error.code(), "invalid_input");
    }
    for (surface, volume) in [(0, 10), (10, 0)] {
        let options = MonteCarloPorosityOptions {
            surface_samples_per_atom: surface,
            volume_samples: volume,
            ..base.clone()
        };
        let error = monte_carlo_porosity(&structure, &table, &options).unwrap_err();
        assert_eq!(error.code(), "invalid_input");
    }
    let error = monte_carlo_porosity(&structure, &BTreeMap::new(), &base).unwrap_err();
    assert_eq!(error.code(), "invalid_input");
    let error = monte_carlo_porosity(&structure, &radii(&[("C", -1.0)]), &base).unwrap_err();
    assert_eq!(error.code(), "invalid_input");
    let error = monte_carlo_porosity(&structure, &radii(&[("C", f64::NAN)]), &base).unwrap_err();
    assert_eq!(error.code(), "invalid_input");
    let empty = StructureBuilder::new("empty", Lattice::cubic(10.0).unwrap())
        .build()
        .unwrap();
    let error = monte_carlo_porosity(&empty, &table, &base).unwrap_err();
    assert_eq!(error.code(), "invalid_input");
}
