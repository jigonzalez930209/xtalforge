# Commands and document

`xtalforge-commands` is the only mutation path. A `Command` returns the new
`Structure` from `apply`; `CommandStack` owns the undo/redo history, the clean
flag and a bounded log. `Document` owns the structure, the stack, the selection,
the atom groups and the origin of each edit.

```rust
use xtalforge::commands::{CommandStack, Origin, atoms::MoveSites};

let mut stack = CommandStack::new();
let mut edited = structure.clone();
stack.push(
    &mut edited,
    Box::new(MoveSites::new(vec![(0, [0.1, 0.0, 0.0])])),
    Origin::User,
)?;
```

## Stack

`CommandStack::push(&mut structure, command, origin)` applies, records and
writes the new structure back; an invalid command leaves both untouched;
`undo(&mut structure)` and `redo(&mut structure)` move through the history.
`can_undo`, `can_redo`, `undo_depth`, `redo_depth`, `is_dirty`, `mark_clean`,
`max_depth`/`set_max_depth` (default 200) and `log()` expose the state.
`MacroCommand` groups commands; `ReplaceStructure`, `SnapshotEdit` and
`StructureOperation` cover whole-structure and function-based edits.

## Document

`Document::new(structure)` starts clean. `apply(command, origin)`, `undo`,
`redo`, `dirty`, `mark_clean`, `structure()`, `selection()` and the atom-group
methods are the public state. `Origin` is `User`, `Script` or `Agent`. The CLI `script` command applies a JSON command list to a structure through the same document; Python and WASM expose the typed object methods and agent verbs instead, as recorded in the parity exceptions.

## Catalogue

- `atoms`: `AddSites`, `DeleteSites`, `SetElement`, `MoveSites`, `SetOccupancy`.
- `bonds`: `AddBond`, `RemoveBond`, `SetBondRules`.
- `cell`: `SetLattice` (`KeepFractional`/`KeepCartesian`), `Supercell`,
  `ShiftOrigin`, `WrapIntoCell`, `TransformCell`, `MakeSlab`.
- `symmetry`: `ReduceToP1`, `FindSymmetry`, `SetSpaceGroup`, `Standardize`,
  `AssignWyckoff`, `Invert`, `DescendToSubgroup`, `MergeDuplicates`.
- `groups`: `AtomGroup`, `AddAtomGroup`, `RemoveAtomGroup`, `SetGroupColor`,
  `SetGroupHidden`.
- `clipboard`: `Fragment`, `copy_selection`, `PasteFragment`, `InsertMolecules`.
- `ff`: `ApplyOptimizedGeometry`, `AddHydrogens`, `Prepare`, `SetAtomTypes`.
- `later`: `SetCharges`, `Interpenetrate`, `MarkConnectionPoints` (Phase 4-6
  wrappers, undoable like every other command).

`CommandRecord` is one logged edit, `PositionPolicy` selects
`KeepFractional`/`KeepCartesian` when the lattice changes, and `GroupStore`
owns the atom groups for `Document`.

Every command is tested for apply and undo; invalid indices and values return
`Error::InvalidInput`. The model-based test `tests/model_undo.rs` runs 24
seeded sequences of 24 mixed atom, bond, cell and whole-structure commands on
a document with an explicit bond, then undoes every applied step to the exact
initial structure and redoes every step to the final structure.

`merge_duplicates(structure, tolerance)` collapses sites closer than the
tolerance after the P1 expansion and remaps explicit bond images; the
`MergeDuplicates` command wraps it for the undo stack.
