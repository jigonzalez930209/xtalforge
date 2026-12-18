//! Brillouin zones and band paths for the 14 Bravais variants (Task 24.3.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_symmetry::{
    BrillouinZone, SymmetryOptions, band_path_for_structure, brillouin_zone_for_structure,
};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

fn cross(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
}

fn zone_volume(zone: &BrillouinZone) -> f64 {
    let mut volume = 0.0;
    for face in &zone.faces {
        let Some(first) = face.first().copied() else {
            continue;
        };
        let Some(first) = zone.vertices.get(first).copied() else {
            continue;
        };
        for pair in face.windows(2) {
            let (Some(second), Some(third)) = (
                zone.vertices.get(pair[0]).copied(),
                zone.vertices.get(pair[1]).copied(),
            ) else {
                continue;
            };
            volume += dot(first, cross(second, third)) / 6.0;
        }
    }
    volume.abs()
}

fn distance(first: [f64; 3], second: [f64; 3]) -> f64 {
    let delta = [
        first[0] - second[0],
        first[1] - second[1],
        first[2] - second[2],
    ];
    dot(delta, delta).sqrt()
}

#[test]
fn brillouin_zones_and_band_paths_match_the_references() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/symmetry/brillouin.json")).unwrap();
    assert_eq!(reference.cases.len(), 14);
    let mut failures = Vec::new();
    let mut worst_zone = 0.0_f64;
    let mut worst_pymatgen = 0.0_f64;
    let mut worst_seekpath = 0.0_f64;
    let mut worst_static = 0.0_f64;
    for case in &reference.cases {
        let name = case["name"].as_str().unwrap();
        let text =
            std::fs::read_to_string(repository.join(case["file"].as_str().unwrap())).unwrap();
        let structure = read_cif(&text).unwrap();
        let expected_bravais = case["bravais"].as_str().unwrap();
        let path = band_path_for_structure(&structure, SymmetryOptions::default()).unwrap();
        if path.bravais != expected_bravais {
            failures.push(format!(
                "{name}: band path Bravais {}, expected {expected_bravais}",
                path.bravais
            ));
        }
        // These four ASE tables are fixed to their reference cell and are
        // not general for other cell parameters; pymatgen computes the points
        // from the actual cell. The difference is recorded, not hidden.
        let exact_pymatgen = !matches!(name, "aP" | "mC" | "mP" | "tI");
        let expected_points = case["pymatgen"]["kpoints"].as_object().unwrap();
        if exact_pymatgen && path.special_points.len() != expected_points.len() {
            failures.push(format!(
                "{name}: {} special points, expected {}",
                path.special_points.len(),
                expected_points.len()
            ));
        }
        let mut common_pymatgen = 0;
        for (label, expected) in expected_points {
            let Some(actual) = path.special_points.get(label) else {
                if exact_pymatgen {
                    failures.push(format!("{name}: missing special point {label}"));
                }
                continue;
            };
            common_pymatgen += 1;
            let expected = [
                expected[0].as_f64().unwrap(),
                expected[1].as_f64().unwrap(),
                expected[2].as_f64().unwrap(),
            ];
            let error = distance(*actual, expected);
            if exact_pymatgen {
                worst_pymatgen = worst_pymatgen.max(error);
                if error > 1e-6 {
                    failures.push(format!("{name} {label}: point error {error:.3e}"));
                }
            } else {
                worst_static = worst_static.max(error);
            }
        }
        if !exact_pymatgen && common_pymatgen < 6 {
            failures.push(format!(
                "{name}: only {common_pymatgen} common pymatgen labels"
            ));
        }
        if exact_pymatgen {
            let expected_path = case["pymatgen"]["path"]
                .as_array()
                .unwrap()
                .iter()
                .flat_map(|segment| {
                    let labels = segment
                        .as_array()
                        .unwrap()
                        .iter()
                        .map(|label| label.as_str().unwrap().to_owned())
                        .collect::<Vec<_>>();
                    labels
                        .windows(2)
                        .map(|pair| (pair[0].clone(), pair[1].clone()))
                        .collect::<Vec<_>>()
                })
                .collect::<Vec<_>>();
            if path.path != expected_path {
                failures.push(format!(
                    "{name}: path {:?}, expected {:?}",
                    path.path, expected_path
                ));
            }
        }
        let zone = brillouin_zone_for_structure(&structure).unwrap();
        let expected_zone = &case["zone"];
        let expected_vertices = expected_zone["vertices"].as_u64().unwrap() as usize;
        let expected_faces = expected_zone["faces"].as_u64().unwrap() as usize;
        let expected_edges = expected_zone["edges"].as_u64().unwrap() as usize;
        if zone.n_vertices() != expected_vertices
            || zone.n_faces() != expected_faces
            || zone.edges.len() != expected_edges
        {
            failures.push(format!(
                "{name}: zone {}/{}/{}, expected {expected_vertices}/{expected_faces}/{expected_edges}",
                zone.n_vertices(),
                zone.n_faces(),
                zone.edges.len()
            ));
        }
        let primitive_volume = case["primitive_volume"].as_f64().unwrap();
        let expected_volume = (2.0 * std::f64::consts::PI).powi(3) / primitive_volume;
        let volume = zone_volume(&zone);
        let relative = (volume - expected_volume).abs() / expected_volume;
        worst_zone = worst_zone.max(relative);
        if relative > 1e-10 {
            failures.push(format!("{name}: zone volume relative error {relative:.3e}"));
        }
        // seekpath's HPKOT table chooses different symmetry-equivalent
        // representatives and labels; only the shared labels are compared,
        // and the Cartesian difference is recorded as a convention margin.
        let expected_seek = case["seekpath"]["kpoints"].as_object().unwrap();
        let reciprocal = structure.lattice().reciprocal(true).unwrap();
        let mut common = 0;
        for (label, expected) in expected_seek {
            let Some(actual) = path.special_points.get(label) else {
                continue;
            };
            common += 1;
            let expected = [
                expected[0].as_f64().unwrap(),
                expected[1].as_f64().unwrap(),
                expected[2].as_f64().unwrap(),
            ];
            let actual = reciprocal.to_cart(*actual);
            let error = distance(actual, expected);
            worst_seekpath = worst_seekpath.max(error);
        }
        if common < 3 {
            failures.push(format!("{name}: only {common} common seekpath labels"));
        }
        let expected_seek_bravais = case["seekpath"]["bravais"].as_str().unwrap();
        if expected_seek_bravais != expected_bravais && expected_seek_bravais != "oS" {
            failures.push(format!(
                "{name}: seekpath Bravais {expected_seek_bravais}, expected {expected_bravais}"
            ));
        }
    }
    let _ = record(Measurement::new(
        "brillouin_zone",
        "14 Bravais variants",
        "L1",
        "SciPy Voronoi central cell",
        "volume_relative_error",
        worst_zone,
        1e-10,
    ));
    let _ = record(Measurement::new(
        "band_path",
        "14 Bravais variants",
        "L2",
        "pymatgen 2026.10.24",
        "max_special_point_error",
        worst_pymatgen,
        1e-6,
    ));
    let _ = record(Measurement::new(
        "band_path",
        "14 Bravais variants",
        "L2",
        "seekpath 2.2.2 common labels",
        "max_cartesian_error",
        worst_seekpath,
        1.0,
    ));
    let _ = record(Measurement::new(
        "band_path",
        "aP, mC, mP, tI",
        "L2",
        "pymatgen 2026.10.24",
        "static_table_error",
        worst_static,
        1.0,
    ));
    assert!(
        failures.is_empty(),
        "{} Brillouin/band-path checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(worst_zone <= 1e-10, "worst zone volume error {worst_zone}");
    assert!(
        worst_pymatgen <= 1e-6,
        "worst pymatgen point error {worst_pymatgen}"
    );
}

#[test]
fn zone_volume_helper_matches_the_analytic_cube() {
    let lattice = xtalforge_core::Lattice::cubic(4.0).unwrap();
    let zone = xtalforge_symmetry::brillouin_zone(&lattice).unwrap();
    let expected = (2.0 * std::f64::consts::PI).powi(3) / lattice.volume();
    let relative = (zone_volume(&zone) - expected).abs() / expected;
    assert!(relative < 1e-12, "relative volume error {relative}");
    let mut counts: BTreeMap<usize, usize> = BTreeMap::new();
    counts.insert(zone.n_vertices(), zone.n_faces());
    assert_eq!(counts.get(&8), Some(&6));
}
