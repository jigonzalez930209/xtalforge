# Phase 23 — Road to 2.0: review, scientific debts and deprecations

**Goal:** close what the 2026-12-10 project review found between `1.14.2` and
the 2.0 freeze: stale roadmap bookkeeping, results that are wrong by design
(native GCMC, MOFid subset, non-runnable RASPA export), the remaining binding
debts, and the formal 1.x deprecation release that AGENTS.md section 5.1
requires before Phase 22 may remove anything.

**Release gates:** `v1.14.3` (Task 23.1), `v1.15.0` (Tasks 23.3-23.4 plus the
Phase 24 harness), `v1.16.0` (Task 23.2 adsorption and porosity), `v1.17.0`
(remaining Task 23.2 items). Phase 22 (`v2.0.0`) starts only when this phase
and the strict validation programme of
[Phase 24](./phase-24-validation.md) are complete or explicitly descoped with
a `Note:`.

Execution order: **23.1 → 24.0 → (23.3, 23.4, 24.1-24.5 in parallel) →
23.2 (each item gated by its Phase 24 oracle) → 24.6-24.15 → Phase 22.**
Phase 24 runs first wherever it can, because every scientific fix below is
accepted only against an independent reference that Phase 24 builds.

---

## Project review (2026-12-10)

This section is the evidence the tasks below are derived from. It records the
state of the tree at `08772c0` (release `1.14.2`).

### Size and shape

| Item | Value |
|---|---|
| Library source (`crates/*/src`) | about 181,000 lines of Rust in 19 crates |
| Largest crates | analysis 24.9k, ff 19.8k, io 13.3k, core 13.1k, cli 11.8k, engines 9.7k |
| Rust tests | about 1,450 `#[test]` functions in 303 targets |
| Python / WASM tests | 19 pytest files (110 tests), 14 wasm-pack suites (58 tests) |
| Browser battery | 68 Playwright checks against gemmi, spglib, ASE, NumPy |
| Cross-surface check | `scripts/check-surfaces.sh`: 97 fields, CLI = Python = WASM |
| Public capabilities | 204 rows in `docs/api/parity.md`, 20 recorded exceptions |
| Roadmap | Phases 0-21 shipped (`v0.0.1` … `v1.14.2`); Phase 22 has 0/10 ticked |

### Development scheme in force

- Phase → Task → Subtask with checkboxes; a subtask is ticked only with code,
  tests, the four surfaces and docs (AGENTS.md section 3).
- Four surfaces in lockstep (Rust, CLI, Python, WASM); one shared version.
- Hard rules: 500-line code files, zero warnings, no panics on input,
  determinism, golden-data validation, directory-scoped commits.
- No GitHub CI by decision (2026-11-08); `scripts/gate.sh` is the local gate
  run on the exact commit before each tag. Only the tag-driven release
  workflow exists.
- Validation layers today: Crystal-Builder golden data (`tests/golden/`),
  curated corpus (`tests/corpus/`, 72 CIF), external subsets
  (`tests/external/`: 18 CoRE MOF, 14 QMOF, 18 tmQM), DScribe/EQeq/sci-form/
  DFTB+ fixtures, the e2e browser battery and the one-off 2026-11-17 campaign.

### Findings

1. **Stale checkboxes.** Subtasks 9.7.2, 10.5.7, 10.6.4, 10.7.3-10.7.5,
   11.4.5, 12.1.4, 12.3.5, 12.4.1, 14.1.5 and 14.2.6 are still `[ ]` although
   Phase 17 (17.1.3-17.1.8) says it finished them. Some of them are only
   partly done (fresh Zeo++/MOFid/RASPA snapshots, Python progress
   callbacks). `index.md` "Current status" is dated 2026-11-13 and says
   "Phases 0-19"; `algorithms/coverage.md` still says the MOF builder has no
   full PORMAKE bundle although `mof-data` ships it.
2. **Wrong-by-design results exposed as normal API.** The native `mof_gcmc`
   is a Henry/Langmuir-level heuristic that is nearly pressure-independent
   (HKUST-1/CO2 323 K 10 bar: `0.15` molecules/cell vs RASPA `11.21 mol/kg`).
   `mof_raspa` writes a skeleton that RASPA cannot run. `mof_mofid` returns
   `unknown` where MOFid returns `rtl` (ABAVIJ). `pore_limiting_diameter` is
   a voxel percolation threshold, not the Zeo++ free-sphere diameter, under a
   name users read as the Zeo++ quantity.
3. **Validation is not reproducible.** The 2026-11-17 campaign (CoRE MOF,
   QMOF, tmQM, pymatgen XRD, ASE neighbours, phonopy, DFTB+, RASPA, Zeo++,
   MOFid) recorded results, but its drivers were not committed. Only the
   browser reference generator (`tests/e2e/reference/generate.py`) and the
   Crystal-Builder golden generators (`scripts/golden/`) are in the tree.
4. **Weak assertions on scientific outputs.** Many tests check finiteness,
   sign or symmetry only: the elastic tensor (symmetric and finite), Widom and
   GCMC (finite), thermochemistry (positive entropy), QEq (sign of charges).
   There are 79 `is_finite()` assertions in `crates/*/tests`. No test uses
   property-based testing, fuzzing, coverage or mutation analysis.
5. **Orthogonal-cell blind spot.** The 1.14.2 standardized/Niggli basis bug
   (moyo column-major read as row-major) survived every golden test until the
   quartz case: the tolerances were tight but the materials were mostly
   orthogonal. Material diversity, not tolerance, was the missing guard.
6. **Deprecation debt before 2.0.** Phase 22 removes text-in/dict-out Python
   functions, loose WASM exports (about 250 exports, about 97 of them
   text-in) and option aliases, but the tree has **no** `#[deprecated]`
   attribute, and AGENTS.md 5.1 requires every item removed in 2.0 to be
   deprecated in a 1.x release first.
7. **Unit convention breach.** `docs/api/naming.md` records the angle
   tolerance in radians in Rust and Python and in degrees in the CLI, while
   AGENTS.md section 8 fixes degrees at every API boundary.
8. **Open binding debts.** At the review, Python progress callbacks and
   `KeyboardInterrupt` for long operations, GIL release in `batch`, NumPy
   results for PXRD, forces, stress and grids (deferred to 2.0), the optional
   threaded WASM build, the playground migration to the object API, the
   `sci-form` GFN methods on CLI/Python/WASM, and the split npm tier upload
   (needs the maintainer's token). Progress, interruption, `batch`, `sci-form`
   and the threaded build closed in Tasks 23.3.1-23.3.4; the rest remain.
9. **Reference environment drift.** The campaign used gemmi 0.7.5, spglib
   2.8.0, ASE 3.29.0 and pymatgen 2026.10.24; the repository `.venv` matches,
   but phonopy, DScribe, RDKit, pyxtal and every external binary (Zeo++,
   RASPA, DFTB+, xTB, MOFid) are absent from this machine and from any
   pinned environment file.
10. **Incomplete parity matrix.** `docs/api/parity.md` has 204 rows but none
    for `ff energy`, `ff optimize`, `ff charges`, `ff vibrations`, `ff thermo`,
    `ff types`, `ff ir`/`ir-born`, `render`, `script`, `trajectory`,
    `spacegroup` and other exported commands, so `scripts/check-parity.sh`
    cannot see them. Phase 24.0.4 rebuilds the inventory from the real
    exports and adds the missing rows.

---

## Task 23.1 — Roadmap and documentation hygiene (`v1.14.3`)

- [x] 23.1.1 Reconcile the stale subtasks
  Description: for each of 9.7.2, 10.5.7, 10.6.4, 10.7.3, 10.7.4, 10.7.5,
  11.4.5, 12.1.4, 12.3.5, 12.4.1, 14.1.5 and 14.2.6, read the Phase 17
  result and the code. Tick it with a `Note: finished by 17.1.x` when it is
  fully done; otherwise keep `[ ]`, add a `Note:` naming the remaining part
  and the Phase 23/24 subtask that now owns it (never delete a subtask).
  Acceptance: `grep '^- \[ \]' docs/roadmap/phase-0*.md phase-1*.md` lists
  only subtasks with a `Note:` that points to an owner.
  Result: ticked 10.5.7, 10.6.4, 10.7.4, 11.4.5 and 14.2.6 with their
  Phase 17 result; 9.7.2, 10.7.3, 10.7.5, 12.1.4, 12.4.1 and 14.1.5 carry a
  Note naming the remaining part and 23.3.1, 23.3.4, 23.3.5, 24.5.9 or the
  Phase 24.8-24.9 oracle that owns it.
- [x] 23.1.2 Phase 0 CI subtasks
  Description: strike 0.8.1-0.8.5 with `~~text~~` and a `Note:` recording
  the 2026-11-08 decision and that `scripts/gate.sh` (17.4.1) replaces them;
  keep the `phase-00-status.md` line consistent.
- [x] 23.1.3 Single source of truth for the status
  Description: rewrite `index.md` "Current status" (date, phases 0-21
  shipped, `v1.14.2` last release, Phases 23/24 before 22) and shrink
  "Known subsets" to the items that are still true; update
  `algorithms/coverage.md` (full PORMAKE behind `mof-data`, recorded DFTB+
  and xTB runs) and `guide/audit.md` so the three pages do not contradict
  each other.
- [x] 23.1.4 Honest labels for heuristic results (docs only)
  Description: until Task 23.2 lands, the API pages, the CLI `--help` text,
  the Python docstrings and the WASM TS doc comments of `mof_gcmc`,
  `mof_raspa`, `mof_mofid` and `pore_limiting_diameter` state in their first
  sentence that the result is a screening estimate or subset and name the
  reference tool. No output shape changes (PATCH release).
  Result: the API pages, CLI help, Python docstrings and WASM doc comments
  now say screening estimate/subset and name the reference tool.
- [ ] 23.1.5 Release `v1.14.3`
  Description: documentation-only patch with the local gate (AGENTS.md 5.4).

## Task 23.2 — Scientific debts (`v1.16.0`, `v1.17.0`)

Each subtask is accepted only when its Phase 24 oracle passes; the oracle is
named in the acceptance line.

### Adsorption and porosity (`v1.16.0`, MOF focus)

- [ ] 23.2.1 Detailed-balance GCMC
  Note: the estimator was replaced on 2026-12-10 by a Metropolis GCMC with
  translation/rotation/insertion/deletion, host-guest and guest-guest LJ plus
  direct Coulomb, block-average errors, mol/kg and cm^3(STP)/g; the old path
  is `henry_screening`. Four tests in `crates/xtalforge-mof/tests/validation_gcmc.rs`
  show the pressure response. Still open: Ewald electrostatics,
  Peng-Robinson fugacity and the RASPA 3-sigma acceptance of 24.9.3.
  Description: replace the heuristic in `xtalforge-mof` with a Metropolis
  grand-canonical Monte Carlo: insertion, deletion, translation and (for
  rigid multi-site guests) rotation moves with the Frenkel-Smit acceptance
  rules; host-guest and guest-guest Lennard-Jones with the same mixing rules
  and tail corrections as RASPA; Ewald electrostatics for charged guests
  (CO2 TraPPE, N2 TraPPE) on a precomputed host grid; Peng-Robinson
  fugacity; seeded RNG, block averages and standard errors in the result.
  Keep the old estimator as `mof_henry_screening` (additive) and deprecate
  nothing here. Inputs: structure, guest, force field, T, list of P, cycles.
  Outputs: absolute and excess loading (molecules/cell, mol/kg, cm^3 STP/g),
  heat of adsorption from fluctuations, error bars. All four surfaces.
  Acceptance: Phase 24.9.3 (ideal-gas box, Langmuir lattice, RASPA on
  HKUST-1/CO2, IRMOF-1/CH4 and ZIF-8/CH4 within 3 combined standard errors).
- [ ] 23.2.2 Widom insertion and Henry coefficient parity
  Note: block-average `henry_error` and the Boltzmann-weighted
  `mean_energy_error` shipped on 2026-12-10. The RASPA five-framework
  comparison under the shared direct truncated-Coulomb/LJ, no-tail model is
  recorded in Task 24.9.2 (`tests/reference/mof/widom.json`, worst 0.622
  sigma Henry factor and 2.699 sigma mean energy); Ewald and tail-correction
  options remain open.
  Description: Ewald for charged probes, tail corrections, blocking-based
  error bars, the same cutoff/shift conventions as RASPA (configurable).
  Acceptance: Phase 24.9.2 (`K_H` and `<U>` within 3 standard errors of
  RASPA on five CoRE MOF frameworks for CH4, CO2, N2).
- [x] 23.2.3 Runnable RASPA export
  Description: `mof_raspa` writes `simulation.input`, the framework CIF with
  charges, `pseudo_atoms.def`, `force_field_mixing_rules.def`,
  `force_field.def` and the molecule definitions for the guests in
  `data/guests.json`, so `simulate` runs without edits.
  Acceptance: Phase 24.9.4 (RASPA 2.0.50 runs every exported case and its
  result equals the in-tree GCMC within error bars).
  Result: the export writes the complete RASPA 2.x layout (simulation input,
  charged P1 CIF, forcefield/local and root force fields, pseudo atoms and
  molecule definitions) with explicit Lorentz-Berthelot cross terms and a
  neutralised pseudo-atom charge sum. Task 24.9.4 records five unmodified
  MOF/CH4 runs at 298 K/1 bar (exit 0, zero warnings, all within 3 combined
  standard errors of the in-tree isotherm) in `tests/reference/mof/raspa.json`
  and `validation_raspa.rs` checks them. Charged-guest isotherms remain under
  the Ewald/Peng-Robinson work in Tasks 23.2.1-23.2.2 and 24.9.3.
- [ ] 23.2.4 Zeo++-compatible pore geometry
  Description: add a radical (power) Voronoi network over atom spheres with
  the Zeo++ radius table option, and compute `D_i` (LCD), `D_f` (PLD) and
  `D_if` exactly as Zeo++ `-res` does; keep the voxel percolation value under
  its own name (`pore_limiting_diameter_voxel`) and make the Zeo++-style value
  the documented default from 2.0 (record in Phase 22). Add Monte-Carlo
  sampled ASA/AV/POAV with Zeo++ semantics (`-sa`, `-vol`, `-volpo`) beside
  the grid values.
  Acceptance: Phase 24.9.1 (CoRE MOF 2019 tabulated Zeo++ values and a
  locally run Zeo++ 0.3: `D_i`, `D_f`, `D_if` within 0.05 A on at least 99 %
  of the validation set; ASA/AV within 2 % MC error).
  Result (partial): `xtalforge-analysis::zeo_pore_geometry` builds the
  periodic radical Voronoi network from the power-diagram cells and their
  polyhedron edges, merges vertices within 0.02 A, measures node/edge
  clearance from the generating atom centres, and finds the maximum
  bottleneck of a non-zero lattice cycle with a potential union-find.
  `PorosityReport`, `PoreDescriptors`, `mof_pores`, `mof_descriptors` and the
  CLI/Python/WASM `porosity` outputs now expose `di`, `df` and `dif` beside
  the voxel `pld`/`pld_voxel` compatibility fields (and `lcd` equals `di`).
  Against the real Zeo++ 0.3 fixture on HKUST-1, MOF-5, ZIF-8, MOF-74 and
  UiO-66 with `zeo_radii`, the worst errors are 1.4e-5 A for D_i, 3.9e-6 A
  for D_f and 1.4e-5 A for D_if (limit 0.05 A); `zeo_pores.rs` asserts all
  three. `monte_carlo_porosity` adds Zeo++ `-sa`, `-vol` and `-volpo`
  estimates with default options (1000 rotated Fibonacci directions per atom,
  100000 uniform cell samples, seed 1), an exact periodic Gram-metric
  distance for skew cells and a periodic bounding-volume tree for shell
  promotion. `PorosityReport` carries `mc_accessible_surface_area`,
  `mc_asa_per_mass`, `mc_accessible_volume`, `mc_probe_occupiable_volume` and
  `mc_pov_per_mass`; `PoreDescriptors` and the CLI/Python/WASM outputs carry
  `mc_asa_m2_g`, `mc_asa_m2_cm3`, `mc_accessible_volume`, `mc_void_fraction`,
  `mc_probe_occupiable_volume` and `mc_pov_per_mass`. Against Zeo++ 0.3 on
  the six fixture cases (`-sa` 10000, `-vol`/`-volpo` 100000) the worst relative
  errors are 0.51 % ASA, 1.21 % AV and 0.59 % POAV (2 % limit);
  `zeo_pores.rs` records all 18 comparisons and `porosity_mc.rs` covers the
  API, analytic limits, determinism and error paths. Pocket-excluded channel
  classification builds the probe-inflated radical Voronoi network, prunes
  nodes/edges at clearance zero and marks components with linearly independent
  periodic cycles as percolating channels; pocket nodes and samples are
  excluded from MC ASA/AV/POAV. `PorosityReport` and
  `PoreDescriptors` expose `zeo_channel_dimension`, the standalone
  `zeo_channel_dimension` helper implements Zeo++ `-chan`, and both match
  Zeo++ 0.3 on the six fixture cases (HKUST-1, MOF-5, ZIF-8, MOF-74, UiO-66
  and the committed `tests/corpus/prepared/pocket-shell.cif`, a 98-atom shell
  with an isolated cavity; dimensionalities 3, 3, 3, 1, 3 and 3). The fixture
  now has six cases with worst errors 0.51 % ASA, 1.21 % AV and 0.59 % POAV,
  and `radical_voronoi` keeps weighted sites with empty power cells as
  zero-volume placeholder cells so inflated networks always cover every atom.
  The 100-framework CoRE campaign and the 2.0 default-name change remain open
  for Task 24.9.1.
- [ ] 23.2.5 MOFid and MOFkey parity
  Description: port the MOFid decomposition (SingleNode and AllNode
  simplifications, linker/node SMILES via the in-tree SMILES writer,
  topology through the canonical net key against the RCSR index, catenation)
  following the published algorithm (Bucior et al., Cryst. Growth Des. 2019),
  as clean-room work from the paper because the reference tool is GPL.
  Acceptance: Phase 24.8.4 (agreement with recorded MOFid outputs on the
  CoRE MOF validation set: topology >= 95 %, node/linker SMILES >= 90 % after
  canonicalization, every disagreement listed in the algorithm page).
- [ ] 23.2.6 Open-metal-site and checker agreement
  Note: `mof_open_metal_sites` now carries the CoRE MOF 2019 criterion and
  validates the full archive (Task 24.8.3); the mofchecker
  local-order-parameter OMS definition and `mof_check` parity remain open for
  Tasks 24.8.1-24.8.2.
  Description: align `mof_open_metal_sites` and `mof_check` with the
  mofchecker definitions (MIT) where they differ, with an option for the
  CoRE MOF 2019 OMS criterion.
  Acceptance: Phase 24.8.2 and 24.8.3.

### Mechanics, defects, disorder, magnetism (`v1.17.0`)

- [x] 23.2.7 Elastic tensor completeness
  Description: symmetry-reduced strain sets, relaxed-ion and clamped-ion
  tensors (internal relaxation at each strain), analytic stress where the
  calculator provides it, Born stability criteria per Laue class,
  Voigt/Reuss/Hill moduli, universal anisotropy, Poisson ratio, and the
  result in Voigt notation with the strain-convention documented.
  Acceptance: Phase 24.7.3 (analytic Lennard-Jones fcc with the Cauchy
  relation, pymatgen `ElasticTensor` moduli on the same C_ij, GULP or LAMMPS
  with the identical potential).
  Result: `elastic_tensor_with_options` adds symmetry-reduced strain probes
  (cubic, hexagonal and tetragonal; reconstructed from the independent
  constants), relaxed-ion L-BFGS relaxation per strained cell, the universal
  anisotropy index and Born stability criteria per lattice system; the
  legacy `elastic_tensor` remains clamped-ion with the same defaults. Rust,
  CLI (`--relax-ions`, `--no-symmetry-reduce`), Python and WASM expose the
  options. `elastic_completeness.rs` checks the LJ fcc analytic C11, C12,
  C44 and Cauchy relation at 1e-6, reduced-vs-full tensors for Si, Mg and
  rutile, and the Born/anisotropy reports. LAMMPS and measured L3 constants
  remain in Task 24.7.10.
- [x] 23.2.8 CrystalNN exact port
  Description: port pymatgen's CrystalNN (MIT) weights, cation/anion logic
  and solid-angle cutoffs bit-for-bit, keeping the current approximation as
  an option until 2.0.
  Acceptance: Phase 24.4.4 (identical neighbour sets and coordination
  numbers to pymatgen on the materials catalogue and the CoRE subset).
  Result: `CrystalNnExact` keeps the old approximation and adds exact
  spherical-polygon Voronoi solid angles, the pymatgen porous and
  electronegativity weights, covalent-radius distance cutoffs, the semicircle
  CN bins and pymatgen's per-atom search-cutoff growth. The six L3 materials
  and all 48 measured catalogue/CoRE structures match the pymatgen neighbour
  sets and coordination numbers at cutoff 7. Four AVIPAX sites retain a 0.002
  rounded-weight difference from the half-space/qhull boundary planes, and
  hBN is skipped because its CIF duplicates sites. The optional
  `cation_anion` oxidation-state filter is a documented deviation: xtalforge
  sites carry an optional charge rather than pymatgen species, and the
  default pymatgen configuration leaves the filter disabled.
- [x] 23.2.9 Multicomponent SQS
  Description: SQS for any number of species and sublattices with pair and
  triplet cluster correlations and the objective of `icet`/`mcsqs`.
  Acceptance: Phase 24.6.5.
  Result: `multicomponent_sqs` now accepts any number of disorder groups and
  split positions, allocates species counts per sublattice, uses site-specific
  centred occupation variables for pair/triplet/quadruplet shells and keeps
  the legacy single-sublattice path unchanged. Rust tests cover two binary
  sublattices and split positions; CLI `features sqs --multicomponent`,
  Python `multicomponent_sqs` and WASM `multicomponent_sqs` cover the same
  case deterministically. The icet `ClusterSpace`/`generate_sqs` oracle
  remains tracked in Phase 24.6.5.
- [x] 23.2.10 Symmetry-distinct interstitials
  Description: Voronoi-node interstitial generation with symmetry
  clustering and a minimum-distance filter, as in
  `pymatgen-analysis-defects` `VoronoiInterstitialGenerator`.
  Acceptance: Phase 24.6.3.
  Result: Voronoi vertices are coalesced, clearance-filtered, single-linkage
  clustered with periodic averaging and grouped with the pymatgen
  `StructureMatcher` tolerances (`ltol = 0.2`, normalized `stol = 0.3`,
  `angle_tol = 5`) while caching exact host symmetry orbits. Quartz now
  yields the same four distinct sites as the reference generator and
  `validation_interstitials.rs` matches all eight catalogue materials,
  including rutile and quartz, at 1e-2 Angstrom (Task 24.6.12).
- [x] 23.2.11 Magnetic asymmetric unit expansion
  Description: expand mCIF magnetic asymmetric units under the full magnetic
  space group (time reversal on moments, axial-vector transformation), not
  only P1 operation loops.
  Acceptance: Phase 24.3.5 (MAGNDATA-style cases match the moments obtained
  with spglib/the reference expansion on every site).
  Result: `expand_magnetic_asymmetric_unit` applies every magnetic operation
  from the mCIF, transforms moments as axial vectors with the time-reversal
  sign and deduplicates coincident images. `validation_magnetic.rs` covers 50
  MAGNDATA/synthetic cases and matches the reference moments within 1e-4 μB;
  `mcif.rs` checks the P1 expansion and duplicate-label handling.
- [x] 23.2.12 Magnetic form factors
  Description: `<j0>` and `<j2>` dipole form factors (International Tables
  C 4.4.5 coefficients) per magnetic ion instead of the normalized X-ray
  shape; data file with provenance.
  Acceptance: Phase 24.10.4.
  Result: the 70 International Tables C 4.4.5 ions are embedded in
  `crates/xtalforge-analysis/data/magnetic_form_factors.json`, exposed as
  `magnetic_form_factor_ion`, `magnetic_form_factor_j2` and
  `magnetic_form_factor_coefficients`, and validated by
  `validation_magnetic_form_factors.rs` (19 ions, coefficients exact, grid
  values at 2.2e-16 relative).
- [x] 23.2.13 Angle-tolerance units
  Description: accept the angle tolerance in degrees on every surface
  (AGENTS.md section 8) through a new canonical option; keep the radians
  option as a deprecated alias (Task 23.4) and remove it in 22.1.4.
  Result: `SymmetryOptions::angle_tolerance_degrees` is the canonical Rust
  option; the legacy `angle_tolerance` radians field is retained for source
  compatibility. Python and the CLI already took degrees and now set the
  canonical field, and the WASM `detect_symmetry`/`Structure.detect_symmetry`
  exports accept an optional degrees argument. `angle_tolerance.rs`, the
  Python detect test, the CLI alias tests and the WASM symmetry test cover
  the unit and warning paths. The runtime deprecation of the radians field
  remains in Task 23.4.1.

## Task 23.3 — Binding and platform debts (`v1.15.0`)

- [x] 23.3.1 Python progress and interruption
  Description: every long operation that takes a `RunControl` in Rust
  (refinements, optimizers, scans, MD, porosity grids, Widom/GCMC, searches,
  workflows) accepts `progress=` and honours `KeyboardInterrupt`; `tqdm`
  integration when installed. Removes the "Python progress callbacks" parity
  exception. Finishes the remaining part of 12.1.4.
  Result: Rust gains additive control variants for every Python long
  operation: `le_bail_with_control`, `pawley_refine_with_control`,
  `refine_phase_with_control`, `run_automatic_with_control`,
  `distance_grid_with_control`, `widom_insertion_with_control`,
  `gcmc_isotherm_with_control`, `random_search_control`,
  `evolutionary_search_control` and `run_workflow_with_control` (the existing
  `RunControl` loops in `minimize_with`, scans, MD and the profile/whole-range
  entries are unchanged). Python exposes `progress=` on `powder_automatic`,
  `powder_lebail`, `powder_pawley`, `powder_refine`, `ff_optimize`,
  `porosity`, `mof_widom`, `mof_gcmc`, `random_search`, `evolutionary_search`
  and `Workflow.run`; the helper accepts a callable receiving event
  dictionaries, a `tqdm` bar or `update(n)` object, or `True` to create a
  `tqdm` bar when installed. Computation releases the GIL and each callback
  checks Python signals; `KeyboardInterrupt` or a callback exception cancels
  the Rust token and is re-raised. `test_progress.py` covers events, `tqdm`
  updates, pre-cancelled controls and interruption; Rust integration tests in
  `profile_refinement.rs`, `automatic.rs`, `porosity.rs`, `validation_gcmc.rs`,
  `search.rs` and `workflow_runner.rs` check the new control paths. The
  "Python progress callbacks" parity exception is removed.
- [x] 23.3.2 GIL release and parallel batch
  Description: `xtalforge.batch.*` releases the GIL and runs in parallel with
  results in input order (rule 6); a test compares 1 and N threads byte for
  byte. Finishes the 12.2.3 note.
  Result: the Python bindings for `read`, `detect_symmetry` and `pxrd` release
  the GIL with `py.detach`, and `xtalforge.batch` dispatches items through a
  bounded `ThreadPoolExecutor` while preserving input order. `read`,
  `detect_symmetry` and `pxrd` accept `threads=`; `test_usability.py` compares
  1 and 4 threads byte for byte for all three helpers and checks ordering and
  the positive-thread error. A GIL-release probe ticks concurrently while a
  200-item batch runs.
- [x] 23.3.3 `sci-form` GFN methods on every surface
  Description: CLI flag, Python and WASM calculator selection for the
  in-process GFN0/GFN1/GFN2 methods; removes that parity exception.
  Result: the calculator-based force-field operations (`ff energy`, `optimize`,
  `vibrations`, `thermo`, `ir`, `selection`, `prepare` and the CLI `raman`/
  `ir-born`) select any registry calculator through CLI `--engine <name>`,
  Python `engine=` and WASM `engine` (default `uff`); `Structure.ff_energy`
  accepts the same optional selector on Python and WASM. The shipped CLI,
  Python wheel and full WASM package enable the `sci-form` feature
  (`wasm32` gets `getrandom/js` so sci-form builds in the browser), while an
  un-featured build returns the registry's typed unavailable error. Tests
  cover GFN0/GFN1/GFN2 water energies against the recorded values, GFN2
  optimization, typed unknown-calculator errors, `ff_energy` object selection
  and the parity exception removal; CLI, Python and WASM build and test with
  the methods enabled.
- [x] 23.3.4 Optional threaded WASM build
  Description: a second package built with `wasm-bindgen-rayon` for
  cross-origin-isolated pages; same results as the single-threaded build
  (determinism test). Finishes 12.3.5.
  Result: `xtalforge-wasm` has an additive `threaded` feature (the
  `wasm-bindgen-rayon` dependency with `no-bundler`, re-exporting
  `initThreadPool` on `wasm32`). `scripts/build-wasm-threaded.sh` builds the
  full `xtalforge-wasm-threaded` package into `pkg/threaded/` with nightly
  `-Z build-std=panic_abort,std`, `+atomics,+bulk-memory,+mutable-globals`,
  shared imported memory with a 1 GiB maximum, TLS exports and the `web`
  target; the default packages remain single-threaded. The generated module
  imports shared memory and creates two Web Workers through
  `initThreadPool(2)`. `crates/xtalforge-wasm/tests/threaded.py` loads both
  packages in a cross-origin-isolated Chromium page and verifies zero workers
  on the default package, two workers on the threaded package, and identical
  version, structure summary, PXRD peak list, supercell CIF and UFF energies
  (exact JSON/number equality). The worker helper emits wasm-bindgen's legacy
  positional-init deprecation notice on the console; it is a dependency
  notice, not a result difference. The threaded artifact skips binaryen
  optimization by default (42 MiB unoptimized) because `wasm-opt -Oz` on the
  ONNX/Parquet surface exceeds the practical build time; `XTALFORGE_WASM_OPT=1`
  opts in.
- [x] 23.3.5 Playground on the object API and parse-once benchmark
  Description: move `Playground*.vue` to the `Structure` handle, add the
  Phase 9 panels that are still missing (compare, deform, Voronoi, Wulff,
  RDF, elastic) and measure the parse-once gain in `benches/compare`.
  Finishes 9.7.2 and 12.4.1.
  Result: `Playground.vue` parses each loaded structure once into the
  WebAssembly `Structure` handle and sends the handle to the structure,
  symmetry, analysis, powder, force-field, MOF and new Features panels;
  transforms and feature operations call object methods (new handle methods
  cover inspection, measurements, symmetry analysis, scene data, PXRD,
  porosity, transforms, matching, deformation, Voronoi, Wulff, RDF, elastic,
  charges, typing, minimization, vibrations and MOF checks, plus camelCase
  aliases matching the documented object interface). Six new standalone
  panels implement compare, deform, Voronoi, Wulff, RDF and elastic in a new
  Features tab. `tests/e2e/reference/features.py` records pymatgen/ASE
  references in `reference.json`; `tests/e2e/test_features_ui.py` checks all
  six panels. `benches/compare/phase24.py` adds `parse_once` and
  `parse_once_text`: twenty MOF-5 summary/bond calls take 197.5 ms vs
  382.1 ms median (1.94×; minimum 196.5 vs 381.4 ms) and baseline.json
  tracks both rows. The tutorial, object API page, playground page and
  performance page record the change; Tasks 9.7.2 and 12.4.1 are closed.
- [ ] 23.3.6 Split npm tiers
  Description: publish the five tier packages with the maintainer's token
  (`scripts/publish-npm-packages.sh`) and record the names in the install
  guide. Maintainer action.

## Task 23.4 — The 1.x deprecation release (`v1.15.0`)

AGENTS.md section 5.1: an item removed in 2.0 must be deprecated in a 1.x
release first. Phase 22 cannot start before this task ships.

- [ ] 23.4.1 Removal inventory
  Description: generate `docs/api/deprecations.json` (and a rendered table
  in `docs/guide/deprecation.md`) listing every item Phase 22 removes or
  renames: Python text-in/dict-out functions, the loose WASM exports and
  `*_info` names, the option aliases of `docs/api/naming.md`, the radians
  angle tolerance, the 1.x list-shaped Python results that become NumPy, the
  heuristic GCMC name. Each entry: surface, old name, replacement, removal
  version.
  Note: the initial 1.15.0 inventory (`docs/api/deprecations.json`) contains
  six entries: the three `UffParams` aliases, Python
  `interpolate_structures`, WASM `supercell_info` and the CLI `--angle-tol`
  alias. The full Phase 22 removal list is not inventoried yet.
- [x] 23.4.2 Emit the deprecations
  Description: `#[deprecated(since = "1.15.0", note = ...)]` in Rust, one
  `DeprecationWarning` per process and name in Python, one console warning
  per page in WASM, one `warning[deprecated_name]` stderr line in the CLI,
  all driven by `deprecations.json`. A test asserts that every inventory
  entry warns on its surface and that no other item does.
  Result: the six entries warn (Rust field attributes, Python
  `DeprecationWarning`, WASM `console.warn` once per page, CLI
  `warning[deprecated_angle_tol]`); `scripts/check-deprecations.sh` checks
  the source link. Runtime assertions cover the CLI alias (including the
  `--angle-tol=...` form) and its non-deprecated name, the Python warning
  once per process followed by a silent `interpolate`, and the WASM warning
  once per page followed by a silent `supercell_text`.
- [x] 23.4.3 Freeze test records the deprecated set
  Description: extend the freeze test so a 1.15+ release cannot drop an item
  that is not in the inventory, and cannot add a deprecation without one.
  Result: `crates/xtalforge/tests/deprecations.rs` freezes the six old names,
  the `1.15.0` since, the `2.0.0` removal and the mechanism for each entry.
- [ ] 23.4.4 Release `v1.15.0`
  Description: with the Phase 24.0 harness and the Phase 24.1-24.5 tiers
  that are green; local gate plus `scripts/validate.sh --tier ci`.

## Task 23.5 — Phase 22 additions

These are new subtasks recorded in `phase-22-v2.md` (numbers 22.1.4-22.1.6,
22.2.3, 22.3.3 and 22.4.4) so the 2.0 break carries the findings above.

- [x] 23.5.1 Add the subtasks to Phase 22 and keep their descriptions in
  sync with Tasks 23.2-23.4 (units, NumPy results, adsorption names, error
  catalogue, schema validation across languages, validation gate).
  Result: added on 2026-12-10 together with the Phase 22 start condition.

## Task 23.6 — Surfaces and docs

- [ ] 23.6.1 Parity matrix, API pages, algorithm pages (GCMC, Widom, Zeo++
  geometry, MOFid, elastic, CrystalNN, SQS, interstitials, magnetic
  expansion and form factors), tutorials, the changelog and AGENTS.md
  section 6 updated for each release of this phase; every closed item leaves
  "Known subsets".

## Release plan

| Version | Contents | Gate |
|---|---|---|
| `1.14.3` | Task 23.1 (docs and roadmap hygiene, honest labels) | local gate |
| `1.15.0` | Tasks 23.3, 23.4; Phase 24.0 harness; Phase 24.1-24.5 tiers | local gate + `validate.sh --tier ci` |
| `1.16.0` | Tasks 23.2.1-23.2.6 (adsorption, porosity, MOFid, checker); Phase 24.8-24.9 | + `validate.sh --tier full` on the MOF sets |
| `1.17.0` | Tasks 23.2.7-23.2.13; Phase 24.6-24.7, 24.10-24.15 | + full validation report published |
| `2.0.0-rc.1` | Phase 22 | Phases 23 and 24 complete; validation report green |
| `2.0.0` | fixes-only after the rc period | release checklist |
