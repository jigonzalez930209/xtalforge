//! Random command sequences undo to the exact initial state (Task 24.14.7).

#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::panic,
    clippy::indexing_slicing
)]

use xtalforge_commands::{
    AddBond, AddSites, Command, DeleteSites, Document, MoveSites, Origin, PositionPolicy,
    SetBondRules, SetElement, SetLattice, SetOccupancy, ShiftOrigin, SnapshotEdit, Supercell,
    TransformCell, WrapIntoCell,
};
use xtalforge_core::{ExplicitBond, Lattice, Site, Structure, StructureBuilder};

struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        self.0 >> 16
    }

    fn index(&mut self, len: usize) -> usize {
        if len == 0 {
            0
        } else {
            (self.next() as usize) % len
        }
    }

    fn fraction(&mut self) -> f64 {
        (self.next() % 10_000) as f64 / 10_000.0
    }
}

fn initial() -> Structure {
    let lattice = Lattice::orthorhombic(5.0, 6.0, 7.0).unwrap();
    StructureBuilder::new("model", lattice)
        .hall("P 1")
        .site(Site::new("Si1", "Si", [0.1, 0.2, 0.3]).unwrap())
        .site(Site::new("O1", "O", [0.4, 0.5, 0.6]).unwrap())
        .site(Site::new("C1", "C", [0.7, 0.8, 0.9]).unwrap())
        .explicit_bond(ExplicitBond {
            i: 0,
            j: 1,
            image: [0, 0, 0],
            order: 1.5,
            remove: false,
        })
        .metadata("origin", serde_json::json!("model"))
        .build()
        .unwrap()
}

fn random_command(rng: &mut Rng, structure: &Structure, step: usize) -> Option<Box<dyn Command>> {
    let sites = structure.sites().len();
    let index = rng.index(sites);
    let element = ["C", "N", "O", "Si", "Fe"][rng.index(5)];
    let command: Box<dyn Command> = match rng.index(14) {
        0 if sites > 0 => Box::new(MoveSites::new(vec![(
            index,
            [rng.fraction(), rng.fraction(), rng.fraction()],
        )])),
        1 if sites > 0 => Box::new(SetElement::new(vec![index], element).ok()?),
        2 if sites > 0 => Box::new(SetOccupancy::new(
            index,
            if rng.next().is_multiple_of(2) {
                0.5
            } else {
                1.0
            },
        )),
        3 => Box::new(AddSites::new(vec![
            Site::new(
                format!("A{step}"),
                element,
                [rng.fraction(), rng.fraction(), rng.fraction()],
            )
            .ok()?,
        ])),
        4 => {
            let keep = if rng.next().is_multiple_of(2) {
                PositionPolicy::KeepFractional
            } else {
                PositionPolicy::KeepCartesian
            };
            let lattice = Lattice::orthorhombic(
                4.0 + rng.fraction() * 4.0,
                5.0 + rng.fraction() * 4.0,
                6.0 + rng.fraction() * 4.0,
            )
            .ok()?;
            Box::new(SetLattice::new(lattice, keep))
        }
        5 => Box::new(ShiftOrigin::new([
            rng.fraction() - 0.5,
            rng.fraction() - 0.5,
            rng.fraction() - 0.5,
        ])),
        6 => Box::new(WrapIntoCell),
        7 if sites >= 2 => {
            let other = (index + 1 + rng.index(sites - 1)) % sites;
            Box::new(AddBond::new(ExplicitBond {
                i: index,
                j: other,
                image: [0, 0, 0],
                order: if rng.next().is_multiple_of(2) {
                    1.5
                } else {
                    2.0
                },
                remove: false,
            }))
        }
        8 => Box::new(SetBondRules::new(
            1.0 + rng.fraction() * 0.2,
            0.3 + rng.fraction() * 0.2,
        )),
        9 => Box::new(SnapshotEdit::new("rename", |current| {
            let mut builder =
                StructureBuilder::new("renamed", *current.lattice()).hall(current.hall());
            for operation in current.operations() {
                builder = builder.operation(*operation);
            }
            for site in current.sites() {
                builder = builder.site(site.clone());
            }
            for bond in current.explicit_bonds() {
                builder = builder.explicit_bond(*bond);
            }
            for (key, value) in current.metadata() {
                builder = builder.metadata(key.clone(), value.clone());
            }
            builder.build()
        })),
        10 if sites <= 4 => Box::new(Supercell::new(2, 1, 1)),
        11 if sites > 1 => Box::new(DeleteSites::new(vec![index])),
        12 => Box::new(TransformCell::new([[1, 1, 0], [0, 1, 0], [0, 0, 1]])),
        _ if sites > 0 => Box::new(MoveSites::new(vec![(
            index,
            [rng.fraction(), rng.fraction(), rng.fraction()],
        )])),
        _ => return None,
    };
    Some(command)
}

#[test]
fn random_command_sequences_undo_and_redo_exactly() {
    let start = initial();
    for seed in 1..=24_u64 {
        let mut rng = Rng(seed);
        let mut document = Document::new(start.clone());
        let mut applied = 0usize;
        for step in 0..24 {
            let Some(command) = random_command(&mut rng, document.structure(), step) else {
                continue;
            };
            if document.apply(command, Origin::Script).is_ok() {
                applied += 1;
            }
        }
        assert!(applied > 0, "seed {seed}: no command applied");
        let final_structure = document.structure().clone();
        for undone in 0..applied {
            assert!(document.undo(), "seed {seed}: undo {undone} failed");
        }
        assert!(!document.undo(), "seed {seed}: extra undo succeeded");
        assert_eq!(
            document.structure(),
            &start,
            "seed {seed}: undo did not restore the initial structure"
        );
        for redone in 0..applied {
            assert!(document.redo(), "seed {seed}: redo {redone} failed");
        }
        assert!(!document.redo(), "seed {seed}: extra redo succeeded");
        assert_eq!(
            document.structure(),
            &final_structure,
            "seed {seed}: redo did not restore the final structure"
        );
    }
}
