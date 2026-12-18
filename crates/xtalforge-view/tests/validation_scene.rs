//! Scene counts and bounding boxes against the P1 cell (Task 24.2.10).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::path::{Path, PathBuf};
use xtalforge_io::read_cif;
use xtalforge_view::{ViewSettings, build_scene};

fn root() -> PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR"))
        .ancestors()
        .find(|candidate| candidate.join("tests").join("corpus").is_dir())
        .expect("repository root")
        .to_path_buf()
}

#[test]
fn scene_counts_and_bounds_follow_the_p1_cell() {
    let repository = root();
    let files = [
        "Si.cif",
        "NaCl.cif",
        "TiO2.cif",
        "quartz.cif",
        "graphite.cif",
        "Al2O3.cif",
        "CaF2.cif",
        "Cu.cif",
    ];
    for file in files {
        let text =
            std::fs::read_to_string(repository.join("tests/corpus/simple").join(file)).unwrap();
        let structure = read_cif(&text).unwrap();
        let p1 = structure.p1().unwrap();
        let graph = structure.bond_graph().unwrap();
        let scene = build_scene(&structure, &ViewSettings::default()).unwrap();
        assert_eq!(scene.atoms.len(), p1.atoms.len(), "{file}: atoms");
        assert_eq!(scene.bonds.len(), graph.bonds.len(), "{file}: bonds");
        assert_eq!(scene.cell_edges.len(), 12, "{file}: cell edges");
        let matrix = p1.lattice.matrix();
        let mut minima = [f64::INFINITY; 3];
        let mut maxima = [f64::NEG_INFINITY; 3];
        for corner in 0..8 {
            let signs = [
                if corner & 1 == 0 { 0.0 } else { 1.0 },
                if corner & 2 == 0 { 0.0 } else { 1.0 },
                if corner & 4 == 0 { 0.0 } else { 1.0 },
            ];
            for axis in 0..3 {
                let value = signs[0] * matrix[0][axis]
                    + signs[1] * matrix[1][axis]
                    + signs[2] * matrix[2][axis];
                minima[axis] = minima[axis].min(value);
                maxima[axis] = maxima[axis].max(value);
            }
        }
        for atom in &scene.atoms {
            for axis in 0..3 {
                assert!(
                    atom.position[axis] >= minima[axis] - 1e-9
                        && atom.position[axis] <= maxima[axis] + 1e-9,
                    "{file}: atom {:?} outside the cell bbox on axis {axis}",
                    atom.position
                );
            }
        }
    }
}
