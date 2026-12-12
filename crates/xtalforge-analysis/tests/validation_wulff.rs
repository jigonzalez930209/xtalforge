//! Wulff shapes against pymatgen (Task 24.6.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_core::{Lattice, SurfaceEnergy, wulff};
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn relative(actual: f64, expected: f64) -> f64 {
    if expected == 0.0 {
        actual.abs()
    } else {
        ((actual - expected) / expected).abs()
    }
}

#[test]
fn wulff_matches_pymatgen_and_the_analytic_cube() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/materials/wulff.json")).unwrap();
    let tolerance = reference.tolerance("relative").unwrap();
    let mut worst = 0.0_f64;
    for case in &reference.cases {
        let rows = case["lattice"].as_array().unwrap();
        let mut matrix = [[0.0; 3]; 3];
        for (row, values) in matrix.iter_mut().zip(rows) {
            for (value, item) in row.iter_mut().zip(values.as_array().unwrap()) {
                *value = item.as_f64().unwrap();
            }
        }
        let lattice = Lattice::new(matrix).unwrap();
        let energies = case["energies"]
            .as_array()
            .unwrap()
            .iter()
            .map(|entry| SurfaceEnergy {
                hkl: [
                    entry["hkl"][0].as_i64().unwrap() as i32,
                    entry["hkl"][1].as_i64().unwrap() as i32,
                    entry["hkl"][2].as_i64().unwrap() as i32,
                ],
                energy: entry["energy"].as_f64().unwrap(),
            })
            .collect::<Vec<_>>();
        let shape = wulff(&lattice, &energies).unwrap();
        worst = worst.max(relative(shape.volume, case["volume"].as_f64().unwrap()));
        worst = worst.max(relative(
            shape.surface_area,
            case["surface_area"].as_f64().unwrap(),
        ));
        let weighted = shape
            .facets
            .iter()
            .map(|facet| facet.energy * facet.fraction)
            .sum::<f64>();
        let variance = shape
            .facets
            .iter()
            .map(|facet| (facet.energy - weighted).powi(2) * facet.fraction)
            .sum::<f64>();
        let anisotropy = variance.sqrt() / weighted;
        let anis_error = relative(anisotropy, case["anisotropy"].as_f64().unwrap());
        worst = worst.max(anis_error);
        let shape_factor = shape.surface_area / shape.volume.powf(2.0 / 3.0);
        worst = worst.max(relative(
            shape_factor,
            case["shape_factor"].as_f64().unwrap(),
        ));
        let mut energy_fractions: BTreeMap<String, f64> = BTreeMap::new();
        for facet in &shape.facets {
            let key = format!("{:.9}", facet.energy);
            *energy_fractions.entry(key).or_default() += facet.fraction;
        }
        for entry in case["energy_fractions"].as_array().unwrap() {
            let energy = entry["energy"].as_f64().unwrap();
            let key = format!("{energy:.9}");
            let actual = energy_fractions.get(&key).copied().unwrap_or(0.0);
            worst = worst.max((actual - entry["fraction"].as_f64().unwrap()).abs());
        }
    }
    let _ = record(Measurement::new(
        "wulff",
        "cube, cubic-mixed and tetragonal energy sets",
        "L2",
        "pymatgen 2026.10.24 WulffShape",
        "max_relative_error",
        worst,
        tolerance,
    ));
    assert!(worst <= tolerance, "worst Wulff error {worst}");
}
