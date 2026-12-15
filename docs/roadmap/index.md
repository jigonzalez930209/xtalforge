# Roadmap

`xtalforge` reproduces everything the headless core of Crystal-Builder does
(the `xtal/` package; the `xtalapp/` GUI is out of scope) as a pure Rust
library, with four surfaces developed at the same pace: **Rust API, CLI, Python,
WebAssembly**.

Each phase has its own file. Inside a phase, work is split into numbered
**tasks** (`N.M`) and each task into **subtasks** (`N.M.K`) with a checkbox.
A subtask is ticked only when implementation, tests, all four surfaces (when
user-visible) and documentation are done. The rules that govern all of this
are in `AGENTS.md` at the repository root.

## Phases

| Phase | File | Goal | Release gate |
|---|---|---|---|
| 0 | [Foundations](./phase-00-foundations.md) | Workspace, rules, CI, docs site, moyo audit, sci-form reuse plan, dependency replacement map, binding architecture, golden-data oracle | none ([remaining work](./phase-00-status.md)) |
| 1 | [Core](./phase-01-core.md) | Elements, lattice, structure, P1, supercell, slab, neighbors, bonding, rings, groups, measures, limits, CIF/POSCAR/XYZ | with Task 2.1: **v0.0.1** |
| 2 | [Symmetry](./phase-02-symmetry.md) | moyo integration, space groups, Wyckoff, standard cells, reduction, subgroups, point groups, Brillouin zone and k-path | v0.0.x |
| 3 | [Formats, commands, view data](./phase-03-formats-commands.md) | All file formats, project files, undo/redo commands, selection, tracking, workspace, view settings and scene data, STL | v0.0.x |
| 4 | [Force fields](./phase-04-force-fields.md) | Calculator API, UFF/UFF4MOF, QEq/EQeq, Ewald, optimizers, scans, vibrations, phonons, thermodynamics, Prepare for simulation, external engines | **v0.1.0** |
| 5 | [Analysis](./phase-05-analysis.md) | PXRD, grids, porosity and accessibility, topology and RCSR, merged nets, interpenetration, overlays, module registry and reports | v0.y |
| 6 | [Builders](./phase-06-builders.md) | Molecules, substituents, fill, carbon, graphene, nanotubes, fullerenes, polymers, MOF builder | v0.y |
| 7 | [Powder refinement](./phase-07-powder.md) | Pattern data, peaks, indexing, Pawley, Rietveld, energy-weighted refinement, automatic run | v0.y |
| 8 | [Agent and distribution](./phase-08-distribution.md) | Session verbs, inspection, MCP server, ML potentials, distribution, performance, API freeze | **v1.0.0** |
| 9 | [Core features](./phase-09-core-features.md) | Structure matcher, strain/rattle/site edits, Voronoi and coordination, BVS/oxidation states, RDF, unique Miller indices and terminations, Wulff, adsorption sites, defects, orderings/SQS, interfaces, elastic tensor, EOS, convex hull | v1.2.0 |
| 10 | [MOF platform](./phase-10-mof.md) | MOF checker and cleaning, SBU/linker deconstruction, topology from structure, MOFid/MOFkey, open metal sites, native PLD/LCD/ASA, Widom/Henry/GCMC, PSM, MOF defects, CoRE MOF/QMOF screening | v1.3.0 |
| 11 | [Usability audit and 1.x polish](./phase-11-usability.md) | Fix the 2026-11-11 usability findings, close the Rust-only parity gaps, deprecation mechanism, recipes | v1.4.0 |
| 12 | [Native bindings](./phase-12-native-api.md) | Object API in Python and JS, NumPy, typed TS results, typed arrays, workers | v1.5.0 |
| 13 | [Ecosystem interoperability](./phase-13-interop.md) | ASE, pymatgen, phonopy, RDKit adapters; QE/CASTEP/VASP outputs/mmCIF/SDF; OPTIMADE, COD, MP | v1.6.0 |
| 14 | [Scientific completeness](./phase-14-completeness.md) | Close every known subset; instrument model, MD, full topology | v1.7.0 |
| 15 | [Performance and scale](./phase-15-performance.md) | Comparative benchmarks, million-atom structures, streaming IO, split WASM | v1.8.0 |
| 16 | [Workflows and provenance](./phase-16-workflows.md) | Declarative workflows, provenance, datasets, deduplication, ML descriptors | v1.9.0 |
| 17 | [Consolidation and trust](./phase-17-consolidation.md) | Close open subtasks and known subsets, Rust-only gaps on every surface, porosity completeness, YAML workflows, local quality gate | v1.10.0 |
| 18 | [Simulation engine bridge](./phase-18-engines.md) | Input sets (VASP, QE, CP2K, LAMMPS, GULP), output parsers, bands and DOS, scheduler jobs | v1.11.0 |
| 19 | [Magnetism, disorder and spectroscopy](./phase-19-magnetism-spectroscopy.md) | Magnetic groups and mCIF, orderings, occupancies, derivative enumeration, neutron/electron diffraction, IR/Raman | v1.12.0 |
| 20 | [Structure generation and search](./phase-20-generation.md) | Wyckoff-constrained random crystals, AIRSS and evolutionary search, prototypes, hypothetical MOFs | v1.13.0 |
| 21 | [ML-ready data and inference](./phase-21-ml.md) | Crystal graphs, exact SOAP/ACSF/MBTR, Parquet datasets and splits, ONNX inference, active learning, Jupyter widget | v1.14.0 |
| 22 | [2.0 redesign and freeze](./phase-22-v2.md) | Remove deprecations, unified options and errors, schema v2, migration guide | **v2.0.0** |
| 23 | [Road to 2.0](./phase-23-road-to-2.md) | 2026-12-10 review, roadmap hygiene, honest GCMC/Widom/RASPA/Zeo++/MOFid results, elastic/CrystalNN/SQS/defect/magnetic debts, binding debts, the 1.x deprecation release | v1.14.3 … v1.17.0 |
| 24 | [Strict validation](./phase-24-validation.md) | Every capability against standard libraries (spglib, gemmi, pymatgen, ASE, cctbx, phonopy, GSAS-II, Zeo++, RASPA, LAMMPS, DScribe, RDKit …) and measured data on a catalogue of well-studied materials; fuzzing, properties, coverage and mutation floors | v1.15.0 … v1.17.0, gate for v2.0.0 |

## Execution order after 1.14.2 (decided 2026-12-10)

Phases 23 and 24 run **before** Phase 22, although they are numbered after
it (numbers are never reused). Order: 23.1 → 24.0 → 23.3/23.4/24.1-24.5 in
parallel → 23.2, each scientific fix accepted only against its Phase 24
oracle → 24.6-24.15 → Phase 22. The [project review](./phase-23-road-to-2.md#project-review-2026-12-10)
at the top of Phase 23 records the evidence; Task 23.1.3 rewrites the
status section below.

## Current status (2026-12-10)

- Phases 0-21 are complete and published up to `v1.14.2` on crates.io, PyPI
  (`xtalforge`), npm (`xtalforge-wasm`), the GitHub release and GitHub Pages.
  `v1.14.2` (2026-11-18) is the validation and correctness patch: the full
  CoRE/QMOF/tmQM archives, real DFTB+/phonopy/MOFid/RASPA runs, the
  standardized/Niggli basis correction, the standalone DFTB+ geometry, the
  PXRD Debye-Waller reference and the split WASM package check. `v1.14.1`
  closed the Phase 21 validation and packaging gaps; `v1.14.0` released
  Phase 21.
- Phase 8 is complete: `xtalforge-agent` (verbs, session, diagnostics, MCP,
  skill), plugins, the Python ML bridge, distribution, benchmarks, robustness,
  tutorials and the API freeze. Phases 9-21 are complete: comparison, edits,
  local environments, surfaces, defects and disorder, interfaces, elasticity,
  EOS and hulls; the MOF platform; the usability fixes; the Python/WASM
  object API; the ecosystem adapters; diffraction, force fields, mesh and
  reports; scale; workflows and provenance; the local gate; the engine
  bridge; magnetism, disorder and spectroscopy; generation and search; and
  ML-ready data and inference.
- Phases 23 (Road to 2.0) and 24 (Strict validation) are in progress and run
  before Phase 22 (2.0 redesign and freeze), which stays 0 of 10. The
  2026-12-10 review at the top of Phase 23 is the evidence: stale checkboxes
  reconciled by Task 23.1, wrong-by-design GCMC/RASPA/MOFid/PLD results,
  non-reproducible campaign drivers, weak scientific assertions, the missing
  material diversity, the absence of any `#[deprecated]` item, the radians
  angle tolerance and the incomplete parity matrix.
- The release workflow is the only GitHub Actions workflow; the CI, rules and
  manual docs workflows were removed by maintainer decision (2026-11-08) to
  avoid runner cost. `scripts/gate.sh` is the local gate run on the exact
  commit before each tag.

### Known subsets

The checkboxes record that the documented local subset is implemented, tested
and exposed on the surfaces. The following reference behaviours are still
subsets or simplified ports; they are listed here rather than hidden and each
one names the Phase 23/24 task that closes it:

- 4.9: the DFTB+ parser is validated against a recorded output and the xTB
  GFN0/GFN1/GFN2 methods are available through `sci-form`; the external
  launchers still need a real binary, so a complete run is not in CI (Phase
  24.7.8). ORCA remains input-only by design.
- 7.x: `indexing_agreement` shipped with tests; the powder demo page is still
  missing (Task 24.5.9).
- 9.3: CrystalNN uses distance, solid-angle and electronegativity weights but
  remains an approximation of pymatgen's bond-order model (Task 23.2.8). The
  elastic tensor now has symmetry-reduced probes, relaxed-ion relaxation,
  Born stability and universal anisotropy (Task 23.2.7).
- 9.5: the ordering search caps decorations and ranks them with the in-process
  Ewald sum; multicomponent multi-sublattice SQS is implemented with pair,
  triplet and quadruplet shells (Task 23.2.9), while the icet oracle remains
  open in 24.6.5.
- 10.2: deconstruction uses the all-node rule with metal-adjacent non-carbon
  atoms in the node; MOFid is a deterministic subset of the published syntax
  and returns `unknown` where the reference tool returns a topology (Task
  23.2.5).
- 10.3: PLD, LCD and channel dimension are voxelized union-find results from
  the distance grid, not the Zeo++ free-sphere quantities (Task 23.2.4). POV
  equals the accessible voxel volume, not Zeo++'s sphere union.
- 10.4: GCMC is a Henry/Langmuir-level screening estimate with an ideal-gas
  chemical potential and no guest-guest interactions (Task 23.2.1); Widom
  uses direct host-guest sums with a 15 A cutoff (Task 23.2.2); the RASPA
  export is a skeleton that RASPA cannot run unmodified (Task 23.2.3).
- 10.x: the full PORMAKE bundle is available behind `mof-data` (2,129 nets and
  867 blocks plus the curated subset). The conversion drops self-loop edges
  and repeated index pairs the quotient builder cannot express; database
  readers work on an extracted directory and `fetch_core_mof`/`fetch_qmof`
  cache the archive.
- 11.1: `--threads` and the Python `threads=`/`set_threads` pool change only
  execution; fixed reductions keep results deterministic. WASM threads need
  cross-origin isolation and stay a recorded exception (Task 23.3.4).
- 11.2-11.3: the facade `write` and Python file helpers need a filesystem;
  WASM offers text/JSON. SMILES embedding keeps the heavy-atom default and
  adds hydrogens only with `hydrogens`/`infer_hydrogens`.
- 17.x: Python progress callbacks for the long operations remain open (Task
  23.3.1); fresh external Zeo++/MOFid/RASPA e2e snapshots remain open (Tasks
  24.8.4, 24.9.1 and 24.9.4); the split npm tier upload needs the
  maintainer's token (Task 23.3.6).
- 19.x: the numeric magnetic reference covers three collinear groups; a
  higher-symmetry magnetic asymmetric unit is not expanded (Task 23.2.11) and
  the magnetic form factor is the normalized X-ray shape (Task 23.2.12).
  Raman needs engine-provided polarizability tensors rather than a native
  model.
- 20.x: the prototype, rod and ionic radius tables are curated subsets and
  WASM checkpoints stay host-side.
- 8.x: every library error exits the CLI with code 3 and Python raises
  `XtalforgeError` (`InputError` for invalid input); the `code` string is the
  discriminator.
- 1.14.2: the campaign drivers that compared CoRE MOF, QMOF and tmQM against
  gemmi, spglib, pymatgen and ASE were not committed; Task 24.0.7 rewrites
  them. Scientific tests that assert only finiteness, sign or symmetry are
  inventoried by Task 24.0.5 and burned down by Task 24.15.2.

## Release milestones

Version rules are defined in `AGENTS.md` section 5. In short:

- **v0.0.1** — Phase 1 complete plus Task 2.1 (moyo integration). The
  "essential core": read a CIF, expand it to P1, detect its space group, build
  supercells and slabs, perceive bonds and rings, write CIF/POSCAR/XYZ, all
  through Rust, CLI, Python and WASM, with docs and demos.
- **v0.0.x** — one PATCH release per completed task group of Phases 2 and 3,
  and of Phase 4 until it is complete.
- **v0.1.0** — Phase 4 complete: force fields and optimizers usable.
- **v0.y.z** — Phases 5 to 7; MINOR bump at each completed phase.
- **v1.0.0** — Phase 8 complete: API frozen, parity matrix closed,
  documentation complete.
- **v1.2.0** — Phase 9 complete: the core features of a standard crystal
  library beyond Crystal-Builder parity (released 2026-11-11).
- **v1.3.0** — Phase 10 complete: the MOF platform (focus of the 2.0 road;
  released 2026-11-12).
- **v1.4.0 … v1.14.0** — Phases 11 to 21, one MINOR release per completed
  phase; every change is backward compatible and anything to be removed is
  deprecated first (Task 11.4.2). `v1.4.0` was released 2026-11-12 with the
  usability audit.
- **v2.0.0** — Phase 22 complete: deprecated surface removed, unified options
  and errors, schema version 2, after a `2.0.0-rc.N` stabilization period.

### Road to 2.0.0 (started 2026-11-11)

The goal is to make xtalforge the default crystal-structure library across
Rust, Python, the CLI and the browser. The plan starts from the core
gap check and usability audit of 2026-11-11 and orders the work by user
impact. **Focus: metal-organic frameworks** (decided 2026-11-11): first the
missing core operations (Phase 9), then the MOF platform (Phase 10), then
remove friction (Phases 11-12), then meet users where they are (Phase 13),
then close the science gaps (Phase 14), then scale (Phases 15-16), then
consolidate (Phase 17) and widen the scope (Phases 18-21: simulation engines,
magnetism and spectroscopy, structure generation, ML), and only then break
the API once (Phase 22). The scope extension was decided on 2026-11-13. No other capability is dropped: the MOF
focus sets priorities inside each phase (table at the end of Phase 10).
Phases 9-21 may overlap; Phase 22 starts when they are
complete or explicitly descoped with a `Note:`.

## Cross-cutting requirements (apply to every phase)

1. Every code file is at most 500 lines (Markdown exempt); data goes to
   `data/`.
2. Language is unrestricted; the former English-only rule is retired
   (2026-11-08).
3. Every user-visible subtask ships four surfaces and docs: Rust, CLI, Python,
   WASM, plus a VitePress API page, and an algorithm page or demo where it
   makes sense.
4. Every ported algorithm is validated against Crystal-Builder or sci-form
   golden data (Task 0.9) with documented tolerances.
5. `CHANGELOG.md`, `docs/api/parity.md` and `AGENTS.md` section 6 are updated
   as part of the work, not afterwards.
6. Each phase ends with a "surfaces and docs" task; it is not optional.
7. Warnings are errors; dead-code, unused and warning-suppression attributes
   are forbidden (AGENTS.md rule 10).
8. Commits are directory-scoped: one directory per commit,
   `feat(<scope>):`/`ref(<scope>):` subject, and the completed tasks listed
   from hardest to easiest in the body (AGENTS.md section 2.1).

## Parity map: Crystal-Builder module to phase

| Crystal-Builder module (`xtal/…`) | Phase |
|---|---|
| `core/` elements, pyykko, lattice, site, structure, molecule, p1, supercell, slab, cellcut, transforms, neighbors, bonding, rings, groups (functional groups), measure, properties, scalars, describe, limits; `io/text.py`, `io/cif_*`, `io/poscar.py`, `io/xyz.py` | 1 |
| `core/` spacegroup, symmetry, subgroups; point-group part of `core/molecule.py`; `analysis/kpath.py` | 2 |
| `io/` all other formats, `io/registry.py`, `io/export.py`, `io/atomic.py`, `io/project.py`, `io/trajectory.py`, `io/pmg.py`; `commands/`; `core/selection.py`, `core/tracking.py`, `core/atom_groups.py`; `workspace.py`, `params.py`, `plugins.py` (registries); `view/`; STL part of `modules/blender.py` | 3 |
| `ff/` (all), `core/prepare.py`, `commands/ff.py`, `commands/prepare.py`, `modules/{forcefield,scan,thermo,qha,dftb,orca,probe,process}.py`, `orca/` | 4 |
| `analysis/` (except kpath), `modules/{pxrd,zeopp,poregrid,report,registry,job,record,stub,net}.py`, `references.py` | 5 |
| `build/`, `carbon/`, `graphene/`, `nanotube/`, `fullerene/`, `polymer/`, `mof/`, `modules/{build,carbon,graphene,nanotube,fullerene,polymer,mof}.py`, `commands/connections.py` | 6 |
| `powder/`, `modules/powder.py` | 7 |
| `agent/`, `cli.py` (completed), ML calculators (`ff/mace`, `ff/orb`, `ff/mattersim`, `ff/ase_engine.py`) | 8 |
| `install.py`, `runtime.py`, Blender rendering in `modules/blender.py`, `xtalapp/` | out of scope (application packaging and GUI) |

## Known risks

- **moyo private APIs.** Niggli, Delaunay and Minkowski reductions exist in
  moyo 0.22 but are crate-private. Plan: propose an upstream PR to export them
  and, until it is released, port the algorithms (MIT OR Apache-2.0 allows it,
  with attribution). Tasks 0.3 and 2.6.
- **Python-only dependencies with no Rust equivalent.** Crystal-Builder uses
  gemmi (CIF, space groups), spglib, scipy (k-d trees, Voronoi, L-BFGS,
  sparse), ASE (band paths, trajectory reading, ML calculators), phonopy
  (phonons, thermodynamics), RDKit (SMILES, sketcher), rietx (indexing,
  Pawley, Rietveld). Each needs a Rust replacement or an explicit decision
  (Task 0.10).
- **Powder refinement.** The numerical core lives in rietx, an external
  Python project with its own kernels (`rietx-kernels`). Phase 7 starts by
  studying it; its license must be verified before porting.
- **Data licensing.** PORMAKE is MIT (verified). The RCSR database snapshots
  (`analysis/data/RCSR*`) and the Zeo++ radii need license checks before
  redistribution (Tasks 5.6.1, 5.2.2 and 6.11.1).
- **500-line limit versus ported code.** Many reference files exceed it
  (Python: `core/prepare.py` 1833, `modules/powder.py` 1893, `mof/build.py`
  1784; sci-form: `space_group_table.rs` 6750, `stereo.rs` 1121, `cell.rs`
  1048). Every port starts with a written split plan.
- **WASM limits.** No threads by default, no filesystem, no subprocesses. The
  parity matrix records each justified exception.
- **Scope size.** Phases 6 and 7 are larger than all the others combined.
  They are staged so each task group ships on its own.
