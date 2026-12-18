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
subsets, simplified ports or unavailable external comparisons; each names its
closing task and the measured size where one exists, rather than hiding it.

**External data and tools**

- Full CoRE MOF 2019 (19,081 CIF), QMOF v18 (20,372 CIF) and tmQM X1-X3
  (108,541 XYZ, 7.2 M atoms) were compared in the 2026-11-17 campaign; the
  committed CI subsets are 18 CoRE CIF, 14 QMOF CIF and 18 tmQM XYZ, and the
  campaign drivers now write the 17-CIF corpus summary under
  `scripts/reference/campaign/` (Task 24.0.7 still needs the full-archive
  rerun). The 72-CIF Crystal-Builder corpus and its 21-CIF COD subset are
  bundled with the repository.
- GSAS-II is available for the neutron cross-check (Task 24.10.7 closed:
  GSAS-II 5.7.3 matches NaCl, Si, CaF2 and LiH positions and normalized
  intensities in `validation_neutron_gsas.rs`) and the profile-function
  cross-check (Task 24.5.12 closed: pseudo-Voigt, TCH and FCJ match GSAS-II
  v5.11.2 at 1e-6 relative via `tests/reference/diffraction/profiles.json`;
  FCJ uses the documented double-precision source mode because stock single
  precision loses about 1e-4 at the endpoint) and the Le Bail/Pawley
  cross-check (Task 24.5.14 closed: GSAS-II v5.11.2 matches synthetic CsCl
  extraction in `validation_lebail_pawley_gsas.rs`, worst Le Bail Rwp
  0.075 pp, Pawley cell 0.017 combined esd and zero 0.023 combined esd; the
  SNIP background inversion was corrected) and the magnetic-powder
  cross-check (Task 24.10.3 closed: GSAS-II v5.11.2 magnetic simulations on
  explicit P1 MnO, NiO and α-Fe2O3 cells match every peak in
  `validation_magnetic_powder_gsas.rs`, positions < 3.6e-14 degree and
  normalized intensities < 1.9e-4 relative). The GSAS-II
  Rietveld/measured-data cross-check stays open (Task 24.5.15), including the
  measured Le Bail/Pawley patterns that are not redistributed. Their
  pymatgen/L1/synthetic-truth comparisons pass against the recorded fixtures
  (2.5e-15 electron, 7e-14 degree neutron positions, 1e-3 intensity targets
  as applicable).
- NIST SRM measured patterns, NIST ISODB isotherms, IZA framework data,
  RRUFF/AMCSD data and MAGNDATA downloads beyond the committed 46 entries are
  not bundled; their licences, citations and on-demand access are recorded in
  `tests/reference/materials/measured_sources.json`, and the NIST SRM
  640f/660c/676a certified values are in `srm_certificates.json` (Task 24.1.5
  closed; certificate line positions checked at 1e-4 degree). The
  reference-molecule fixture covers 17 molecules: 12 NIST CCCBDB Release 22
  experimental geometries with citations, RDKit BDC/BTC/porphine, analytic
  ferrocene and ideal C60; linear CO2/HCN are classified as `D*h`/`C*v`
  (Task 24.1.4 closed).
- Real DFTB+ 25.1 and xTB 6.8.0 binaries are not redistributed; the committed
  fixture records 29 external-engine cases (DFTB+ methane/water/benzene/BDC
  and xTB GFN2 plus 20 GFN0/1/2 molecules, Task 24.7.8). `mio` lacks Si and
  Zn, and ASE uses older CODATA constants (~8e-9 relative, tolerance 1e-7
  relative); ORCA stays input-only by design. The external-engine launchers
  run in CI with scripted engines and a live binary rerun stays an optional
  host check.
- UFF is compared numerically with sci-form on two small molecules and the
  tmQM subset covers one complex for each of 18 metals (Sc-Ir); no published
  UFF energy exists for the 18 CoRE MOF subset and UFF energy/forces/stress on
  larger periodic cells are not cross-validated by LAMMPS (Tasks 24.7.1 and
  24.7.10). Charge models are validated (Task 24.7.9 closed): QEq matches Open
  Babel on five molecules within 1.2e-5 e (RASPA has no QEq), EEQ matches
  dftd4 periodic EEQ2019 within 2.8e-8 e, and EQeq matches the authors'
  program on all 18 CoRE frameworks within 2.1e-4 e; the DDEC6 mean absolute
  errors (5.152 e QEq, 0.464 e EQeq) are reported rather than gated. LAMMPS
  lacks the UFF pair style, so the UFF silicon/two-MOF LAMMPS elastic
  cross-check and measured elastic L3 report remain open (Task 24.7.10); the
  LJ fcc analytic constants and pymatgen moduli already pass.
- `cctbx` is available for element tables, space groups and subgroup data;
  `cctbx`'s full maximal-subgroup list, R.I.N.G.S. primitive rings, the Khronos
  glTF validator and a SHELX checker are absent. The accepted measured
  deviations are: 2,229 oriented coordinate-template positions and one
  non-standard Hall placeholder (all 530 Hall settings match symbols,
  operations, multiplicities and absence signatures); 3 of 80 layer groups
  (52/62/64) differ by origin/setting alias; 2 MAGNDATA entries (0.1026 and
  0.1043) excluded from the 50-case fixture; 4 of 14 Brillouin-zone cells
  (aP/mC/mP/tI) use fixed ASE tables; 9 tmQM bond differences are extra
  metal-ligand pairs from the Cordero radius rule; CHA is absent from the
  corpus. See `docs/algorithms/validation.md` for each row.

**Models and screening outputs**

- PXRD uses the IT92 scattering table only (no Waasmaier-Kirfel option) and
  its pymatgen intensity tolerance is 2e-2, with the measured worst deviation
  1.6e-2 on corundum; the CIF anisotropic tensors now follow the cctbx
  reciprocal-length convention with site-symmetry projection and image
  rotation, and Si/NaCl/CaF2/quartz/calcite/Al2O3 are in the structure-factor
  fixture (Tasks 24.5.1, 24.5.2, 24.5.11 and 24.2.1). Measured NIST
  SRM/GSAS-II comparisons remain open as above.
- The native pore descriptors now carry `di`, `df` and `dif` from a periodic
  radical Voronoi network matching Zeo++ 0.3 `-res`: on the five prepared
  MOFs with the Zeo radii all three diameters are within 1.4e-5 A (worst
  error; 0.05 A limit). The old `pld`/`pld_voxel` value remains the voxel
  percolation threshold in 1.x (`pld` becomes `df` in 2.0). `mc_*` fields add
  Zeo++-style Monte-Carlo ASA/AV/POAV and pocket-excluded
  `zeo_channel_dimension` beside the voxel counts; on the six fixture cases
  (five prepared MOFs and pocket-shell) the worst relative differences from
  the Zeo++ 0.3 fixture are 0.51 % ASA, 1.21 % AV and 0.59 % POAV (2 % limit)
  and every channel dimensionality matches `-chan`. The 100-framework CoRE
  comparison and the 2.0 default-name change stay open (Tasks 23.2.4 and
  24.9.1).
- GCMC is now a detailed-balance Metropolis estimator, but lacks Ewald
  electrostatics and Peng-Robinson fugacity: HKUST-1 CO2 at 323 K and 10 bar
  gives 14.3 mol/kg against RASPA 2.0.50's 11.21 mol/kg (28 % gap), and
  HKUST-1 CH4 gives 2.3/13.5/26 molecules/cell at 1/10/100 bar (Task 23.2.1,
  Task 24.9.3 open). The RASPA export writes the complete 2.x layout; the five
  unmodified CH4 exports at 298 K/1 bar run in RASPA 2.0.50 with exit 0 and
  zero warnings and match the in-tree isotherm within 3 combined standard
  errors (largest loading z 2.34, energy z 2.32; Tasks 23.2.3 and 24.9.4
  closed). Charged-guest isotherms stay open with the Ewald/Peng-Robinson
  work in Tasks 23.2.1-23.2.2 and 24.9.3. Widom uses direct host-guest sums with a 15 A
  cutoff; the five-framework RASPA comparison under the same
  direct-Coulomb/no-tail model is recorded in Task 24.9.2
  (`tests/reference/mof/widom.json`, worst 0.622 sigma Henry factor and
  2.699 sigma mean energy), while Ewald and tail corrections remain open
  (Task 23.2.2).
- MOFid is a deterministic subset: on the one ABAVIJ reference framework the
  external tool returns `rtl` topology with a pyridine-carboxylate linker
  while xtalforge returns `unknown` and a different linker (Task 23.2.5,
  24.8.4 open). `mof_open_metal_sites` now implements the CoRE MOF 2019
  plane criterion (`criterion="core"`): 19,077/19,081 presence agreement and
  19,075/19,081 exact element sets on the full archive, with all six
  disagreements listed (Task 24.8.3); mofchecker's local-order-parameter
  definition differs on 3/18 subset frameworks and 8/29 sampled frameworks and
  remains a documented definition difference under Task 23.2.6. `mof_check`,
  MOFid/CrystalNets and PORMAKE/mofchecker rebuild comparisons remain open
  (Tasks 24.8.1-24.8.2, 24.8.4, 24.8.6-24.8.8). All 2,909 keyed RCSR CGD
  entries now self-identify, and the 2019-06-01 snapshot lacks the RCSR
  weaving subset (`pcu-c`, `dia-c`, `srs-c`) and MFI (Task 24.8.5).
- Experimental BET and pore benchmarks are reported as deviations rather
  than pass/fail (Task 24.9.6): six MOFs and four simplified zeolites are
  compared in the validation report; geometric ASA is +50 % to +197 % above
  BET for the nine accessible frameworks (the simplified SOD CIF is blocked
  by extra-framework Na/Cl, -100 %), MOF LCDs are within 9.5 %, and zeolite
  PLDs are 9-25 % below published apertures.
- The MOF builder ships the full PORMAKE 0.2.3 bundle behind `mof-data`
  (2,129 topologies and 867 blocks) plus the curated default six-topology /
  eight-block subset; the conversion drops self-loop edges the quotient
  builder cannot express, and the RCSR index has 22 unkeyed entries of 2,931
  (2,909 keyed) (Tasks 23.2.5 and 24.8.5-24.8.6).
- Crystal-Builder ZTC/schwarzite reference distributions are unavailable;
  the recorded goldens cover the gyroid and Schwarz P cells (Task 24.11.9
  open). Prototype library: 19 curated Strukturbericht/AFLOW entries; ionic
  radii: 48 Shannon CN-VI entries; rod groups: all 75 groups; layer groups:
  all 80 groups (Tasks 20.3.1, 24.11.7; WASM keeps checkpoints host-side).
- The ETKDG+MMFF molecule-geometry campaign embedded 643 of the 1,000 ChemBL
  molecules (343 skipped above 200 atoms, 5 ETKDG failures, 9 other
  failures); no molecule meets the 0.05 A/5 degree bound (median bond error
  0.202 A, angle 35.5 degrees). On 11 small molecules the CLI matches RDKit
  at 0.049 A/4.03 degrees, with carboxylates, benzoic acid, propyne and CO2
  outside the bound (Task 24.11.1, 24.11.16 open). The fragment library has
  49 entries with 1.016 A minimum distance (bound 0.4 A); the SMILES campaign
  passes 1,000/1,000 parse, graph and isomeric matches and OpenSMILES 39
  valid / 7 invalid cases.
- The YAML workflow reader supports 31 official yaml-test-suite cases with
  375 remaining cases listed as skipped in
  `tests/reference/workflow/yaml_test_suite.json` (Task 24.13.5). The ML
  streaming campaign covered 90 CIFs (72 corpus + 18 CoRE) and matched
  DScribe on 68 SOAP, 67 ACSF and 54 compact MBTR structures; one malformed
  CIF, 11 structures above 1,000 atoms and 10 disordered structures are
  skipped, and MBTR periodic weighting remains a documented limitation.
  Descriptor fast-path SOAP remains an approximation (Tasks 24.13.2/24.13.4;
  see `docs/algorithms/ml.md`).
- `ff_ir` fixed-charge dipole derivatives and Raman tensors are documented
  approximations requiring engine-provided tensors; the Born-charge path and
  the phonopy-spectroscopy values match at 1e-12 relative (Tasks 24.7.5,
  24.10.5 and 24.10.10).
- The combined magnetic ordering fixture covers 3 fixed primitive two-magnetic
  site cells; the larger sign-pattern API remains limited by
  `max_candidates`/`max_orderings` (Task 24.10.6). The MAGNDATA/magnetic
  fixture covers 50 cases (46 MAGNDATA + 4 synthetic) within 1e-4 μB.
- The Ewald comparison in `validation_ewald_pymatgen.rs` remains at 1e-7
  relative because of the self-energy convention; the analysis Ewald used by
  orderings now matches pymatgen to about 1e-9 eV on the ordering fixture
  (Tasks 24.7.2/24.6.4). The LAMMPS elastic cross-check and measured Si,
  diamond, NaCl and MgO L3 report remain open (Task 24.7.10).

**Surfaces, packaging and process**

- WASM has no filesystem or subprocesses; optional threaded WASM needs
  cross-origin isolation and is built by `scripts/build-wasm-threaded.sh`
  (Tasks 23.3.4/12.3.5). The Python/WASM parity exceptions `ff_ir_born`,
  `render`, `script` and `trajectory` are recorded in `docs/api/parity.md`;
  Python progress callbacks/KeyboardInterrupt were closed by Task 23.3.1,
  the playground object-API migration, Phase 9 panels and parse-once
  benchmark were closed by Task 23.3.5, and the split npm tier upload
  (Task 23.3.6, maintainer token) remains open.
- The 919-row validation matrix records the surface existence tests (L0) for
  every export; rows whose scientific oracle is still open remain L0 or cite
  the committed fixture and are listed above. The test-strength baseline is
  empty (Task 24.15.2 weak-assertion part closed); coverage floors and mutation
  survivors are not recorded yet (Task 24.0.8), the 10-minute per-target
  fuzzing sessions were not run in this change (Task 24.0.10), and the full
  archives are outside CI (Task 24.0.7). The `campaign`/`full` validation
  gates and the 2.0 freeze remain Task 24.15.4.
- The 1.x error contract is still one CLI exit code (3) for every library
  error and `XtalforgeError` in Python; unified category exit codes,
  Python exception subclasses and the error-code catalogue are Phase 22
  (Tasks 22.2.1-22.2.3). The 6 deprecated names in
  `docs/api/deprecations.json` are the only 1.15 deprecations so far (Task
  23.4.1 full inventory open).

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
