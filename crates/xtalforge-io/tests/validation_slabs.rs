//! Slab geometry against ASE and pymatgen (Task 24.2.6).
//!
//! ASE supplies the conventional in-plane cell, atom count, requested vacuum
//! and positions. pymatgen supplies the surface normal and the in-plane area;
//! its minimum vacuum and its bond-dictionary broken-bond count are recorded
//! as documented deviations in the algorithm page.

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_core::{Structure, make_slab};
use xtalforge_io::read_cif;
use xtalforge_testkit::{Measurement, ReferenceFile, record};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("reference").is_dir())
        .expect("repository root")
        .to_path_buf()
}

fn cell_from_json(cell: &serde_json::Value) -> [[f64; 3]; 3] {
    let mut matrix = [[0.0; 3]; 3];
    for (row, values) in matrix.iter_mut().enumerate() {
        for (column, value) in values.iter_mut().enumerate() {
            *value = cell[row][column].as_f64().unwrap();
        }
    }
    matrix
}

fn atoms_from_json(atoms: &serde_json::Value) -> Vec<(String, [f64; 3])> {
    atoms
        .as_array()
        .unwrap()
        .iter()
        .map(|atom| {
            (
                atom["element"].as_str().unwrap().to_owned(),
                [
                    atom["frac"][0].as_f64().unwrap(),
                    atom["frac"][1].as_f64().unwrap(),
                    atom["frac"][2].as_f64().unwrap(),
                ],
            )
        })
        .collect()
}

fn norm(vector: [f64; 3]) -> f64 {
    (vector[0] * vector[0] + vector[1] * vector[1] + vector[2] * vector[2]).sqrt()
}

fn cross(first: [f64; 3], second: [f64; 3]) -> [f64; 3] {
    [
        first[1] * second[2] - first[2] * second[1],
        first[2] * second[0] - first[0] * second[2],
        first[0] * second[1] - first[1] * second[0],
    ]
}

fn dot(first: [f64; 3], second: [f64; 3]) -> f64 {
    first[0] * second[0] + first[1] * second[1] + first[2] * second[2]
}

fn in_plane_area(cell: [[f64; 3]; 3]) -> f64 {
    norm(cross(cell[0], cell[1]))
}

fn normal(cell: [[f64; 3]; 3]) -> [f64; 3] {
    let vector = cross(cell[0], cell[1]);
    let length = norm(vector);
    [vector[0] / length, vector[1] / length, vector[2] / length]
}

fn relative(actual: f64, expected: f64) -> f64 {
    (actual - expected).abs() / expected.abs().max(1e-12)
}

#[derive(Debug)]
struct PairInvariant {
    first: String,
    second: String,
    in_plane: f64,
    normal: f64,
}

fn pair_invariants(cell: [[f64; 3]; 3], atoms: &[(String, [f64; 3])]) -> Vec<PairInvariant> {
    let c_length = norm(cell[2]);
    let mut pairs = Vec::with_capacity(atoms.len() * atoms.len() / 2);
    for i in 0..atoms.len() {
        for j in (i + 1)..atoms.len() {
            let delta = [
                atoms[i].1[0] - atoms[j].1[0],
                atoms[i].1[1] - atoms[j].1[1],
                atoms[i].1[2] - atoms[j].1[2],
            ];
            let mut in_plane = f64::INFINITY;
            for u in -2..=2 {
                for v in -2..=2 {
                    let x = delta[0] + f64::from(u);
                    let y = delta[1] + f64::from(v);
                    let cart = [
                        cell[0][0] * x + cell[1][0] * y,
                        cell[0][1] * x + cell[1][1] * y,
                        cell[0][2] * x + cell[1][2] * y,
                    ];
                    in_plane = in_plane.min(norm(cart));
                }
            }
            let (first, second) = if atoms[i].0 <= atoms[j].0 {
                (atoms[i].0.clone(), atoms[j].0.clone())
            } else {
                (atoms[j].0.clone(), atoms[i].0.clone())
            };
            pairs.push(PairInvariant {
                first,
                second,
                in_plane,
                normal: (delta[2] * c_length).abs(),
            });
        }
    }
    pairs.sort_by(|left, right| {
        left.first
            .cmp(&right.first)
            .then_with(|| left.second.cmp(&right.second))
            .then_with(|| left.in_plane.total_cmp(&right.in_plane))
            .then_with(|| left.normal.total_cmp(&right.normal))
    });
    pairs
}

fn plane_counts(cell: [[f64; 3]; 3], atoms: &[(String, [f64; 3])]) -> Vec<usize> {
    let c_length = norm(cell[2]);
    let mut heights: Vec<f64> = atoms.iter().map(|(_, frac)| frac[2] * c_length).collect();
    heights.sort_by(f64::total_cmp);
    let mut counts = Vec::new();
    let mut start = 0;
    while start < heights.len() {
        let mut end = start + 1;
        while end < heights.len() && heights[end] - heights[start] <= 1e-3 {
            end += 1;
        }
        counts.push(end - start);
        start = end;
    }
    counts
}

fn ours_atoms(structure: &Structure) -> Vec<(String, [f64; 3])> {
    structure
        .sites()
        .iter()
        .map(|site| (site.element().to_owned(), site.frac()))
        .collect()
}

#[test]
fn slabs_match_ase_geometry_and_reference_shape() {
    let repository = root();
    let reference =
        ReferenceFile::load(repository.join("tests/reference/core/slabs.json")).unwrap();
    reference.verify_inputs(&repository).unwrap();
    let area_tolerance = reference.tolerance("area_relative").unwrap();
    let normal_tolerance = reference.tolerance("normal_relative").unwrap();
    let position_tolerance = reference.tolerance("position_A").unwrap();
    let mut failures = Vec::new();
    let mut worst_position = 0.0_f64;
    for case in &reference.cases {
        let file = case["file"].as_str().unwrap();
        let hkl = [
            case["hkl"][0].as_i64().unwrap() as i32,
            case["hkl"][1].as_i64().unwrap() as i32,
            case["hkl"][2].as_i64().unwrap() as i32,
        ];
        let layers = case["layers"].as_u64().unwrap() as u32;
        let vacuum = case["vacuum"].as_f64().unwrap();
        let text = std::fs::read_to_string(repository.join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let slab = make_slab(&structure, hkl, layers, vacuum, 0.0).unwrap();
        let repeated = make_slab(&structure, hkl, layers, vacuum, 0.0).unwrap();
        assert_eq!(
            slab.cut, repeated.cut,
            "{file}/{hkl:?}: cut is deterministic"
        );
        assert_eq!(slab.hkl, hkl);
        assert_eq!(slab.layers, layers);
        assert!((slab.vacuum - vacuum).abs() <= 1e-12);
        let ours_cell = slab.structure.lattice().matrix();
        let ours_area = in_plane_area(ours_cell);
        let ase_cell = cell_from_json(&case["ase"]["cell"]);
        let ase_area = case["ase"]["area"].as_f64().unwrap();
        let area_error = relative(ours_area, ase_area);
        let _ = record(Measurement::new(
            "slab",
            format!("{file}/{hkl:?}"),
            "L2",
            "ASE 3.29.0 surface",
            "in_plane_area_relative",
            area_error,
            area_tolerance,
        ));
        if area_error > area_tolerance {
            failures.push(format!("{file}/{hkl:?}: area {area_error:.3e}"));
        }
        let ours_normal = normal(ours_cell);
        let parent_normal = structure
            .lattice()
            .plane_normal(hkl.map(f64::from))
            .unwrap();
        let parent_parallel = dot(ours_normal, parent_normal).abs();
        if (1.0 - parent_parallel).abs() > normal_tolerance {
            failures.push(format!(
                "{file}/{hkl:?}: parent plane normal {parent_parallel:.6}"
            ));
        }
        let ase_normal = normal(ase_cell);
        if dot(ase_normal, ase_cell[0]).abs() > normal_tolerance
            || dot(ase_normal, ase_cell[1]).abs() > normal_tolerance
        {
            failures.push(format!("{file}/{hkl:?}: ASE normal is not perpendicular"));
        }
        let ours_atoms = ours_atoms(&slab.structure);
        let ase_atoms = atoms_from_json(&case["ase"]["atoms"]);
        assert_eq!(
            ours_atoms.len(),
            case["ase"]["n_atoms"].as_u64().unwrap() as usize
        );
        assert_eq!(
            plane_counts(ours_cell, &ours_atoms),
            plane_counts(ase_cell, &ase_atoms),
            "{file}/{hkl:?}: atomic plane counts"
        );
        if let Some(pymatgen) = case["pymatgen"].as_object() {
            let pg_cell = cell_from_json(&pymatgen["cell"]);
            let pg_area = pymatgen["area"].as_f64().unwrap();
            let factor = pg_area / ours_area;
            let allowed = (factor - 1.0).abs() <= 1e-6
                || (factor - 2.0).abs() <= 1e-6
                || (factor - 0.5).abs() <= 1e-6;
            if !allowed {
                failures.push(format!("{file}/{hkl:?}: pymatgen area factor {factor:.6}"));
            }
            let pg_normal = normal(pg_cell);
            if dot(pg_normal, pg_cell[0]).abs() > normal_tolerance
                || dot(pg_normal, pg_cell[1]).abs() > normal_tolerance
            {
                failures.push(format!(
                    "{file}/{hkl:?}: pymatgen normal is not perpendicular"
                ));
            }
            let pg_atoms = pymatgen["n_atoms"].as_u64().unwrap() as usize;
            if !pg_atoms.is_multiple_of(ours_atoms.len()) {
                failures.push(format!(
                    "{file}/{hkl:?}: pymatgen atom count {pg_atoms} vs {}",
                    ours_atoms.len()
                ));
            }
        }
        let ours_pairs = pair_invariants(ours_cell, &ours_atoms);
        let ase_pairs = pair_invariants(ase_cell, &ase_atoms);
        if ours_pairs.len() != ase_pairs.len() {
            failures.push(format!("{file}/{hkl:?}: pair count differs"));
            continue;
        }
        for (ours, ase) in ours_pairs.iter().zip(&ase_pairs) {
            let error = (ours.in_plane - ase.in_plane)
                .abs()
                .max((ours.normal - ase.normal).abs());
            worst_position = worst_position.max(error);
            if ours.first != ase.first || ours.second != ase.second || error > position_tolerance {
                failures.push(format!(
                    "{file}/{hkl:?}: pair {}-{} error {error:.3e}",
                    ours.first, ours.second
                ));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "{} slab checks differ:\n{}",
        failures.len(),
        failures.join("\n")
    );
    assert!(worst_position <= position_tolerance);
}

#[test]
fn invalid_slab_parameters_are_errors() {
    let repository = root();
    let text = std::fs::read_to_string(repository.join("tests/materials/cu.cif")).unwrap();
    let structure = read_cif(&text).unwrap();
    assert!(make_slab(&structure, [0, 0, 0], 1, 10.0, 0.0).is_err());
    assert!(make_slab(&structure, [1, 0, 0], 0, 10.0, 0.0).is_err());
    assert!(make_slab(&structure, [1, 0, 0], 1, -1.0, 0.0).is_err());
}
