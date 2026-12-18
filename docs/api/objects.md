# Object API, arrays and batches (Phase 12)

The 1.x text/dict API remains supported. Phase 12 adds object-oriented
handles (`structure_handle`), NumPy/typed-array input and output
(`structure_from_arrays`, `typed_arrays`), typed results (`typed_results`)
and batch helpers (`batch_api`) on top of it.

## Python `Structure`

`xtalforge.Structure(text, format_hint="")` and `Structure.from_cif(text)`
parse once. The handle exposes the common operations as methods:

```python
s = xtalforge.Structure(cif)
s.supercell(2, 2, 2).slab(1, 1, 1, layers=2, vacuum=10).write("slab.cif")
s.positions, s.frac_positions, s.cell, s.numbers     # NumPy arrays
s.to_dict(), s.to_json(), s.to_format("poscar")
s.set_positions(frac), s.add_hydrogens(), s.ff_energy(engine="gfn2")
```

Free functions with a text first argument accept a `Structure` too; the
wrapper converts it to its JSON document. The legacy return shape is a dict;
`Structure.to_dict()` is the same shape.

## Typed results

`SymmetryDataset`, `PxrdPattern`, `PorosityReport` and `OptimizeResult` are
dict subclasses with `to_dict()`, a rich `__repr__` and `_repr_html_`. They
are accepted anywhere the old dict was, so 1.x code keeps working. The
`mypy --strict` stub has no `Any` in a public signature
(`scripts/check-python-stubs.sh` plus the stub test).

## NumPy in and out

- `positions` (cartesian, Angstrom), `frac_positions`, `cell`, `numbers`.
- `Structure.from_arrays(cell, numbers, frac=... | cart=...)` validates the
  shapes and atomic numbers with `InputError`.
- `set_positions(array)` returns a new P1 structure.
- PXRD `two_theta`/`intensity`, scene buffers and meshes are arrays in the
  WASM object API (below); Python returns lists/NumPy where the underlying
  result is sampled data.

## Batch helpers

`xtalforge.batch.read(paths)`, `batch.detect_symmetry(texts)` and
`batch.pxrd(texts)` return lists in input order; the functions are
deterministic and do not reorder results. Each accepts `threads=` (the
default is the number of items capped at the CPU count). The underlying Rust
`read`, `detect_symmetry` and `pxrd` bindings release the GIL while they
parse, search or compute, so worker threads run concurrently; `pxrd` uses one
internal worker per item because the batch level owns the parallelism.

## JavaScript / TypeScript object API

The WASM package exports a `Structure` class:

```js
const s = Structure.fromText(cif, "cif");
const cell = s.supercell(2, 2, 2);
cell.positions;        // Float64Array, xyz
cell.fracPositions;    // Float64Array
cell.cell;             // Float64Array, row-major 3x3
cell.numbers;          // Uint8Array
cell.toCif(); cell.toPoscar(); cell.toJson();
```

`scene_buffers`, `pxrd_buffers` and `mesh_buffers` return
`Float64Array`/`Float32Array`/`Uint8Array`/`Uint32Array` views for zero-copy
rendering. The typed interface is `crates/xtalforge-wasm/ts/xtalforge-object.d.ts`
and is checked by `scripts/check-ts-any.sh`; the legacy text/dict exports keep
their generated loose signatures until 2.0 (recorded in the parity matrix).

`crates/xtalforge-wasm/js/structure-registry.js` registers handles with
`FinalizationRegistry`, `js/worker.js` runs supercell/slab/P1/PXRD/symmetry in
a Web Worker, and `js/node.js` provides Node `read`/`write` file helpers.

The handle also carries the inspection, measurement, symmetry-analysis,
scene, porosity, PXRD, transform, matcher, deformation, Voronoi, Wulff, RDF,
elastic, force-field and MOF methods used by the playground panels
(`bonds`, `rings`, `groups`, `neighbors`, `distance`/`angle`/`torsion`,
`wyckoff`, `brillouinZone`, `kpath`, `toleranceLadder`, `diagnose`,
`porosity`, `pxrdPattern`, `sceneData`, `meshStl`, `writeFormat`,
`asymmetrize`, `standardize`, `primitive`, `reduceStructure`,
`matchStructure`, `deformStructure`, `voronoiJson`, `radialDistributionJson`,
`wulffJson`, `elasticTensorJson`, `ffCharges`, `ffTypes`, `ffOptimize`,
`ffVibrations`, `mofCheckJson`, `mofPoresJson`, `mofMofidJson` and
`mofDeconstructJson`). The camelCase aliases `toCif`, `toJson`, `toPoscar`,
`detectSymmetry`, `addHydrogens`, `setPositions` and `ffEnergy` match the
typed interface.

## Parse-once gain

A handle owns the parsed Rust value; repeated calls (bonds, rings, summary,
supercell, slab, PXRD, symmetry, Voronoi, Wulff, RDF, elastic and the feature
exports) do not tokenize or parse the CIF again. On MOF-5, twenty
summary-plus-bond calls took 197.5 ms median (196.5 ms minimum) through the
`Structure` handle against 382.1 ms (381.4 ms minimum) through the text API —
about **1.9×** faster. The benchmark rows are `parse_once` and
`parse_once_text` in `benches/compare/phase24.py`; the playground uses the
same handle, including the new compare, deform, Voronoi, Wulff, RDF and
elastic panels. The text API keeps its old behaviour for compatibility.

## Ecosystem adapters

`Structure.from_ase`, `from_pymatgen`, `from_rdkit`, `to_ase`,
`to_pymatgen`, `to_rdkit`, `to_phonopy_atoms` and
`xtalforge.get_symmetry_dataset` are documented in the
[interoperability page](./interop.md).
