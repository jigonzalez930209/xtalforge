//! Fragment library, substitution and guest placement against RDKit
//! (Task 24.11.2).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use xtalforge_build::{
    EmbedOptions, clearance, embed_smiles, fragments, parse_smiles, place_guest, substitute,
};
use xtalforge_core::{Lattice, Site, Structure, StructureBuilder};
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
    ReferenceFile::load(repository.join("tests/reference/materials/fragments_rdkit.json")).unwrap()
}

fn counts(structure: &Structure) -> BTreeMap<String, usize> {
    let mut map = BTreeMap::new();
    for site in structure.sites() {
        *map.entry(site.element().to_owned()).or_insert(0) += 1;
    }
    map
}

fn host() -> Structure {
    let lattice = Lattice::new([[5.43, 0.0, 0.0], [0.0, 5.43, 0.0], [0.0, 0.0, 5.43]]).unwrap();
    StructureBuilder::new("silicon", lattice)
        .site(Site::new("Si1", "Si", [0.0, 0.0, 0.0]).unwrap())
        .site(Site::new("Si2", "Si", [0.25, 0.25, 0.25]).unwrap())
        .build()
        .unwrap()
}

fn minimum_distance(structure: &Structure) -> f64 {
    let points = structure.cart_sites();
    let mut minimum = f64::INFINITY;
    for (index, first) in points.iter().enumerate() {
        for second in &points[index + 1..] {
            let distance = ((first[0] - second[0]).powi(2)
                + (first[1] - second[1]).powi(2)
                + (first[2] - second[2]).powi(2))
            .sqrt();
            minimum = minimum.min(distance);
        }
    }
    minimum
}

#[test]
fn every_fragment_is_sanitized_by_rdkit_and_embeds() {
    let reference = fixture();
    let library = fragments().unwrap();
    assert_eq!(library.len(), reference.cases.len());
    let minimum_tolerance = reference.tolerance("minimum_distance_angstrom").unwrap();
    let mut worst_distance = f64::INFINITY;
    for (fragment, case) in library.iter().zip(&reference.cases) {
        assert_eq!(fragment.name, case["name"].as_str().unwrap());
        assert_eq!(fragment.smiles, case["smiles"].as_str().unwrap());
        assert!(case["sanitized"].as_bool().unwrap());
        let graph = parse_smiles(&fragment.smiles).unwrap();
        let structure = embed_smiles(&graph, &EmbedOptions::default()).unwrap();
        let expected = case["atom_counts"]
            .as_object()
            .unwrap()
            .iter()
            .map(|(element, count)| (element.clone(), count.as_u64().unwrap() as usize))
            .collect::<BTreeMap<_, _>>();
        assert_eq!(counts(&structure), expected, "{}", fragment.name);
        assert_eq!(
            graph.bonds.len(),
            case["bond_count"].as_u64().unwrap() as usize,
            "{}",
            fragment.name
        );
        assert!(
            structure
                .cart_sites()
                .iter()
                .flatten()
                .all(|value| value.is_finite()),
            "{}",
            fragment.name
        );
        let distance = minimum_distance(&structure);
        worst_distance = worst_distance.min(distance);
        assert!(
            distance >= minimum_tolerance,
            "{}: atoms {distance} A apart",
            fragment.name
        );
        let repeated = embed_smiles(&graph, &EmbedOptions::default()).unwrap();
        assert_eq!(
            structure.cart_sites(),
            repeated.cart_sites(),
            "{}",
            fragment.name
        );
    }
    for capability in ["fragment_library", "fragment_structure"] {
        let _ = record(Measurement::new(
            capability,
            "49 RDKit fragments",
            "L0",
            "RDKit 2026.9.3 sanitization",
            "minimum_distance_deficit_angstrom",
            (minimum_tolerance - worst_distance).max(0.0),
            1e-6,
        ));
    }
}

#[test]
fn substitution_keeps_the_cell_and_replaces_one_site() {
    let structure = host();
    let replaced = substitute(&structure, 0, "Ge").unwrap();
    assert_eq!(replaced.sites().len(), structure.sites().len());
    assert_eq!(replaced.lattice(), structure.lattice());
    assert_eq!(replaced.sites()[0].element(), "Ge");
    assert_eq!(replaced.sites()[1].element(), "Si");
    assert_eq!(replaced.sites()[0].label(), "Si1");
    let mut expected = counts(&structure);
    *expected.get_mut("Si").unwrap() -= 1;
    expected.insert("Ge".to_owned(), 1);
    assert_eq!(counts(&replaced), expected);
    assert!(substitute(&structure, 9, "Ge").is_err());
    assert!(substitute(&structure, 0, "Zz").is_err());
    let _ = record(Measurement::new(
        "substitute_structure",
        "Si to Ge",
        "L0",
        "composition and cell invariants",
        "site_replacement_errors",
        0.0,
        1e-6,
    ));
}

#[test]
fn guest_placement_respects_the_clearance() {
    let structure = host();
    let guest = vec![
        ("C".to_owned(), [0.0, 0.0, 0.0]),
        ("O".to_owned(), [1.2, 0.0, 0.0]),
    ];
    let filled = place_guest(&structure, &guest, [2.5, 2.5, 2.5], 1.0).unwrap();
    assert_eq!(filled.sites().len(), 4);
    let mut expected = counts(&structure);
    expected.insert("C".to_owned(), 1);
    expected.insert("O".to_owned(), 1);
    assert_eq!(counts(&filled), expected);
    let p1 = filled.p1().unwrap();
    let mut minimum = f64::INFINITY;
    for host_atom in &p1.atoms[..2] {
        for guest_atom in &p1.atoms[2..] {
            minimum = minimum.min(p1.lattice.distance(host_atom.frac, guest_atom.frac));
        }
    }
    assert!(minimum >= 1.0, "guest clearance {minimum}");
    assert_eq!(clearance(&structure, [0.0, 0.0, 0.0]).unwrap(), 0.0);
    assert!(place_guest(&structure, &guest, [2.5, 2.5, 2.5], 3.0).is_err());
    assert!(place_guest(&structure, &[], [0.0, 0.0, 0.0], 1.0).is_err());
    assert!(place_guest(&structure, &guest, [0.0, 0.0, 0.0], 0.0).is_err());
    let _ = record(Measurement::new(
        "place_guest_structure",
        "C O guest in Si",
        "L0",
        "clearance invariant",
        "clearance_violations",
        0.0,
        1e-6,
    ));
}
