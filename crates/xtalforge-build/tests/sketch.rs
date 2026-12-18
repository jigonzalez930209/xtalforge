//! Integration tests for the sketch data model and SMILES writer (Tasks 6.1.5
//! and 6.1.6).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_build::{RDKIT_BEHAVIOUR_INVENTORY, Sketch, SketchAtom, SketchBond, from_smiles};

#[test]
fn ethanol_round_trips_through_smiles() {
    let sketch = from_smiles("CCO").unwrap();
    assert_eq!(sketch.atoms.len(), 3);
    assert_eq!(sketch.bonds.len(), 2);
    let text = sketch.to_smiles().unwrap();
    let again = from_smiles(&text).unwrap();
    assert_eq!(again.atoms.len(), 3);
    assert_eq!(again.bonds.len(), 2);
    assert_eq!(
        again
            .atoms
            .iter()
            .map(|atom| atom.element.as_str())
            .collect::<Vec<_>>(),
        ["C", "C", "O"]
    );
}

#[test]
fn benzene_round_trips_with_aromatic_bond_orders() {
    let sketch = from_smiles("c1ccccc1").unwrap();
    assert_eq!(sketch.atoms.len(), 6);
    assert_eq!(sketch.bonds.len(), 6);
    assert!(sketch.bonds.iter().all(|bond| bond.order == 1.5));
    let text = sketch.to_smiles().unwrap();
    let again = from_smiles(&text).unwrap();
    assert_eq!(again.atoms.len(), 6);
    assert_eq!(again.bonds.len(), 6);
    assert!(again.bonds.iter().all(|bond| bond.order == 1.5));
}

#[test]
fn atom_removal_renumbers_bonds() {
    let mut sketch = Sketch::new();
    for (index, element) in ["C", "N", "C", "O"].iter().enumerate() {
        sketch.add_atom(SketchAtom {
            element: (*element).to_owned(),
            position: [index as f64, 0.0],
            charge: 0,
            hydrogens: 0,
            isotope: None,
            stereo: None,
        });
    }
    sketch
        .add_bond(SketchBond {
            a: 0,
            b: 1,
            order: 1.0,
            direction: None,
        })
        .unwrap();
    sketch
        .add_bond(SketchBond {
            a: 1,
            b: 2,
            order: 1.0,
            direction: None,
        })
        .unwrap();
    sketch
        .add_bond(SketchBond {
            a: 2,
            b: 3,
            order: 2.0,
            direction: None,
        })
        .unwrap();
    sketch.remove_atom(1).unwrap();
    assert_eq!(sketch.atoms.len(), 3);
    assert_eq!(sketch.bonds.len(), 1);
    assert_eq!(sketch.bonds[0].a, 1);
    assert_eq!(sketch.bonds[0].b, 2);
    assert_eq!(sketch.bonds[0].order, 2.0);
    assert_eq!(sketch.to_smiles().unwrap(), "C.C=O");
}

#[test]
fn charges_survive_the_round_trip() {
    let sketch = from_smiles("[NH4+]").unwrap();
    assert_eq!(sketch.atoms.len(), 1);
    assert_eq!(sketch.atoms[0].charge, 1);
    let text = sketch.to_smiles().unwrap();
    assert!(text.contains('+'));
    let again = from_smiles(&text).unwrap();
    assert_eq!(again.atoms[0].element, "N");
    assert_eq!(again.atoms[0].charge, 1);
}

#[test]
fn double_bond_directions_survive_the_round_trip() {
    for smiles in ["F/C=C/F", "F/C=C\\F", "C/C=C/C", "C/C=C\\C"] {
        let sketch = from_smiles(smiles).unwrap();
        assert_eq!(sketch.to_smiles().unwrap(), smiles);
    }
}

#[test]
fn isotopes_and_stereo_survive_the_round_trip() {
    let chiral = from_smiles("[13C@@H](F)(Cl)Br").unwrap();
    assert_eq!(chiral.atoms[0].isotope, Some(13));
    assert_eq!(chiral.atoms[0].stereo, Some(true));
    let text = chiral.to_smiles().unwrap();
    assert!(text.contains("[13C@"), "{text}");
    let again = from_smiles(&text).unwrap();
    assert_eq!(again.atoms[0].isotope, Some(13));
    assert!(again.atoms[0].stereo.is_some());

    let water = from_smiles("[2H]O[3H]").unwrap();
    assert_eq!(water.atoms[0].isotope, Some(2));
    assert_eq!(water.atoms[2].isotope, Some(3));
    let text = water.to_smiles().unwrap();
    assert!(text.contains("[2H]") && text.contains("[3H]"), "{text}");
}

#[test]
fn chiral_ring_closures_keep_absolute_parity() {
    for (smiles, expected) in [
        ("[C@H]1(F)CCCC1C", "[C@@H]1(CCCC1C)F"),
        ("F[C@H](CCCC1C)1", "F[C@@H]1CCCC1C"),
        ("F[C@@H]1CCCC(C)1", "F[C@@H]1CCCC1C"),
        ("C1[C@H](F)C[C@@H](C)CC1", "C1[C@@H](C[C@H](CC1)C)F"),
        ("[13C@@H](F)(Cl)Br", "[13C@H](Br)(Cl)F"),
    ] {
        let sketch = from_smiles(smiles).unwrap();
        assert_eq!(sketch.to_smiles().unwrap(), expected, "{smiles}");
    }
}

#[test]
fn aromatic_nh_and_branched_ring_openings_round_trip() {
    for smiles in [
        "c1ccc2[nH]ccc2c1",
        "c1ccc2c(c1)[nH]c1ccccc12",
        "C1CC2CCC1CC2",
    ] {
        let sketch = from_smiles(smiles).unwrap();
        let text = sketch.to_smiles().unwrap();
        let again = from_smiles(&text).unwrap();
        assert_eq!(again.atoms.len(), sketch.atoms.len(), "{smiles} -> {text}");
        assert_eq!(again.bonds.len(), sketch.bonds.len(), "{smiles} -> {text}");
        if smiles.contains("[nH]") {
            assert!(text.contains("[nH]"), "{smiles} -> {text}");
        }
    }
}

#[test]
fn disconnected_sketches_keep_both_components() {
    let sketch = from_smiles("C.C").unwrap();
    assert_eq!(sketch.atoms.len(), 2);
    assert!(sketch.bonds.is_empty());
    let again = from_smiles(&sketch.to_smiles().unwrap()).unwrap();
    assert_eq!(again.atoms.len(), 2);
}

#[test]
fn invalid_operations_are_rejected() {
    let mut sketch = Sketch::new();
    sketch.add_atom(SketchAtom {
        element: "C".to_owned(),
        position: [0.0, 0.0],
        charge: 0,
        hydrogens: 0,
        isotope: None,
        stereo: None,
    });
    assert!(
        sketch
            .add_bond(SketchBond {
                a: 0,
                b: 1,
                order: 1.0,
                direction: None,
            })
            .is_err()
    );
    assert!(
        sketch
            .add_bond(SketchBond {
                a: 0,
                b: 0,
                order: 1.0,
                direction: None,
            })
            .is_err()
    );
    assert!(
        sketch
            .add_bond(SketchBond {
                a: 0,
                b: 0,
                order: 1.0,
                direction: None,
            })
            .is_err()
    );
    assert!(sketch.remove_atom(7).is_err());
    assert!(Sketch::new().to_smiles().is_err());
}

#[test]
fn the_rdkit_inventory_is_data() {
    assert!(RDKIT_BEHAVIOUR_INVENTORY.len() >= 5);
    assert!(
        RDKIT_BEHAVIOUR_INVENTORY
            .iter()
            .any(|(name, _)| *name == "aromaticity perception")
    );
}
