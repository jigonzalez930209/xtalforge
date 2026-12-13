//! Exact pymatgen-compatible CrystalNN coordination (Task 23.2.8).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_core::{CoordinationStrategy, coordination, voronoi, voronoi_exact};
use xtalforge_io::read_cif;

fn shells(file: &str) -> Vec<(String, usize)> {
    let text = std::fs::read_to_string(format!(
        "{}/../../tests/materials/{file}",
        env!("CARGO_MANIFEST_DIR")
    ))
    .expect("material");
    let structure = read_cif(&text).expect("CIF");
    let p1 = structure.p1().expect("P1");
    (0..p1.atoms.len())
        .map(|index| {
            let shell = coordination(
                &structure,
                index,
                CoordinationStrategy::CrystalNnExact { cutoff: 7.0 },
            )
            .expect("CrystalNN exact");
            (p1.atoms[index].element.clone(), shell.number)
        })
        .collect()
}

#[test]
fn the_exact_voronoi_grows_open_cells() {
    let text = std::fs::read_to_string(format!(
        "{}/../../tests/external/core_mof/AVIPAX_clean_pacman.cif",
        env!("CARGO_MANIFEST_DIR")
    ))
    .expect("CoRE structure");
    let structure = read_cif(&text).expect("CIF");
    let exact = voronoi_exact(&structure, 7.0).expect("exact Voronoi");
    let approximate = voronoi(&structure, 7.0).expect("approximate Voronoi");
    let index = exact
        .cells
        .iter()
        .zip(&approximate.cells)
        .position(|(exact, approximate)| exact.neighbors.len() != approximate.neighbors.len())
        .expect("a cell that needs a larger cutoff");
    assert_eq!(exact.cells[index].neighbors.len(), 21);
    assert!(approximate.cells[index].neighbors.len() < 21);
    let covered: f64 = exact.cells[index]
        .neighbors
        .iter()
        .map(|neighbor| neighbor.solid_angle)
        .sum();
    assert!(
        (covered - 4.0 * std::f64::consts::PI).abs() < 1e-3,
        "covered {covered} sr"
    );
}

#[test]
fn the_exact_voronoi_strategy_reports_the_six_nacl_faces() {
    let text = std::fs::read_to_string(format!(
        "{}/../../tests/materials/nacl.cif",
        env!("CARGO_MANIFEST_DIR")
    ))
    .expect("material");
    let structure = read_cif(&text).expect("CIF");
    let shell = coordination(
        &structure,
        0,
        CoordinationStrategy::VoronoiExact {
            cutoff: 7.0,
            solid_angle_min: 0.0,
        },
    )
    .expect("Voronoi exact");
    assert_eq!(shell.number, 6);
    assert_eq!(shell.neighbors.len(), 6);
}

#[test]
fn the_six_l3_materials_match_pymatgen_coordination_numbers() {
    for (file, element, expected) in [
        ("si.cif", "Si", 4),
        ("nacl.cif", "Na", 6),
        ("nacl.cif", "Cl", 6),
        ("cscl.cif", "Cs", 8),
        ("cscl.cif", "Cl", 8),
        ("caf2.cif", "Ca", 8),
        ("caf2.cif", "F", 4),
        ("rutile.cif", "Ti", 6),
        ("rutile.cif", "O", 3),
        ("srtio3.cif", "Sr", 12),
        ("srtio3.cif", "Ti", 6),
    ] {
        let found = shells(file);
        let values: Vec<usize> = found
            .iter()
            .filter(|(symbol, _)| symbol == element)
            .map(|(_, number)| *number)
            .collect();
        assert!(!values.is_empty(), "{file}: no {element} sites");
        assert!(
            values.iter().all(|number| *number == expected),
            "{file}: {element} coordination {values:?}, expected {expected}"
        );
    }
}
