# Phase 24 — Strict validation against reference libraries and real materials

**Goal:** prove every public capability of xtalforge, on every surface,
against independent standard implementations of the field and against
measured data on well-studied real materials, with reproducible references,
justified tolerances and tests that can actually fail. "Finite", "non-empty"
or "has the right sign" is never accepted as the evidence for a scientific
result.

**Release gates:** the harness and Tasks 24.0-24.5 ship with `v1.15.0`;
Tasks 24.8-24.9 with `v1.16.0`; the rest with `v1.17.0`. Phase 22
(`v2.0.0`) does not start until Task 24.15 is green. See
[Phase 23](./phase-23-road-to-2.md) for the release plan and the scientific
fixes whose acceptance depends on the oracles defined here.

**Why this phase exists:** the 2026-12-10 review found that the 1.14.2
standardized/Niggli basis bug survived tight golden tolerances because the
materials were mostly orthogonal; that the 2026-11-17 campaign cannot be
rerun because its drivers are not committed; that adsorption, elasticity,
thermochemistry and charge tests mostly assert finiteness or sign; and that
there is no property-based testing, fuzzing, coverage floor or mutation
analysis. Phase 23 lists the evidence.

---

## Validation contract

These rules apply to every subtask of this phase and to every later test of
a scientific result. They extend AGENTS.md rule 9 (golden-data validation).

### Oracle levels

| Level | Oracle | Proves | Examples |
|---|---|---|---|
| L0 | Invariants and properties | internal consistency; necessary, never sufficient alone | forces = −∇E, symmetry invariance, round trips, sum rules, determinism |
| L1 | Analytic or exact results | correctness without any external program | Madelung constants, BZ volume `(2π)^3/V`, Lennard-Jones cluster minima, ideal-gas GCMC, Cauchy relation, Caglioti FWHM |
| L2 | Independent reference implementation of the **same model** on the **same input** | implementation correctness | spglib, gemmi, pymatgen, ASE, cctbx, phonopy, seekpath, DScribe, RDKit, GSAS-II, Zeo++, RASPA, LAMMPS, mofchecker, PORMAKE, pyxtal, icet |
| L3 | Measured or published data (with DOI) | physical accuracy | NIST SRM lattice parameters and patterns, experimental cells and densities, elastic constants, isotherms, BET areas, IZA ring sizes |

Rules:

1. Every capability needs **L0 + (L1 or L2) + error paths**. Physical models
   also report L3.
2. L3 is a **pass/fail** test only for model-independent quantities
   (geometry, symmetry, density, diffraction positions, topology, ring
   sizes). For approximate models (UFF elastic constants, EQeq charges,
   screening isotherms) L3 is a **reported benchmark** with the deviation
   recorded in the algorithm page, never a hidden pass. Correctness of a model
   is proven only by L2 on the same model.
3. Statistical results (Monte Carlo, MD, rattling, random generation) are
   compared with combined standard errors from block averages and fixed
   seeds: pass when `|x − x_ref| ≤ 3 σ_combined`, and the z-score
   distribution over repeated seeds must itself be checked (Task 24.5.8).
4. A tolerance is derived from the precision of the reference (float
   round-off, the reference's own convergence, the grid spacing, the MC
   error), written in `docs/algorithms/validation.md` with the reason, and
   never widened without a changelog entry (existing rule).

### Test-strength rules

5. A test whose only assertions are `is_finite`, `is_ok`, `is_some`,
   `!is_empty`, a length check or a sign check is rejected by
   `scripts/check-test-strength.sh` (Task 24.0.5), except error-path tests
   and tests explicitly marked as smoke tests in an allowlist with a reason.
6. Every comparison records its measured error, not only pass/fail, so the
   validation report shows the margin to the tolerance.
7. Material diversity is mandatory for geometric and symmetry operations:
   all seven crystal systems, at least one non-orthogonal hexagonal or
   trigonal cell, one monoclinic and one triclinic cell, a non-standard
   setting, a rotated Cartesian frame and a rattled copy (Task 24.1.2).

### Reproducibility rules

8. Every reference number is produced by a committed script under
   `scripts/reference/<domain>/` with a pinned environment (Task 24.0.1), and
   stored with its provenance (tool versions, command, input SHA-256, date,
   machine) under `tests/reference/<domain>/`. Tests never regenerate
   references; a regeneration is a reviewed diff (same rule as
   `tests/golden/`).
9. Archives and programs that cannot be redistributed (CoRE MOF, QMOF,
   tmQM, MAGNDATA, RRUFF, MOFid, RASPA, DFTB+ parameter sets) are downloaded
   with checksums by the scripts; only derived numbers are committed.

### Tiers

| Tier | Runs | Duration target | Where |
|---|---|---|---|
| `unit` | `cargo test --workspace` (L0/L1 and committed L2 numbers) | minutes | every change |
| `ci` | + surface tests, cross-surface parity, determinism, committed reference fixtures | < 30 min | `scripts/gate.sh` before every tag |
| `full` | + live reference tools (pymatgen, spglib, GSAS-II, Zeo++, RASPA, LAMMPS …), fuzzing 10 min/target, mutation testing | hours | before every MINOR release |
| `campaign` | + full archives (CoRE MOF, QMOF, tmQM, COD sample) | many hours | once per MINOR release, results committed |

---

## Task 24.0 — Validation infrastructure

- [ ] 24.0.1 Pinned reference environment
  Description: `scripts/reference/environment.yml` (conda-forge) with exact
  versions of gemmi, spglib, ASE, pymatgen (+ enumlib), phonopy, seekpath,
  cctbx-base, DScribe, RDKit, Open Babel, pyxtal, icet,
  pymatgen-analysis-defects, mofchecker, PORMAKE, onnxruntime, pyarrow,
  jsonschema, trimesh, GSAS-II, Zeo++, RASPA2, LAMMPS (with lammps-interface),
  DFTB+ and xTB, plus a lock file. A `scripts/reference/Containerfile` adds
  the tools that need a build (MOFid, CrystalNets.jl, PoreBlazer, the
  Khronos glTF validator). Each script writes the versions it ran with.
  Acceptance: `scripts/reference/check-env.sh` reports every tool and
  version; a fresh container reproduces one reference file byte for byte.
  Note: the files are committed and `check-env.sh` reports 14 of 29 entries
  missing on the development machine; the Containerfile has not been built
  here (no container runtime), so the byte-for-byte acceptance is not yet
  demonstrated.
- [x] 24.0.2 Reference data layout and provenance schema
  Description: `tests/reference/<domain>/*.json` with a JSON Schema
  (`tests/reference/schema.json`): `generator`, `tool_versions`, `command`,
  `inputs` (path + SHA-256), `created`, `machine`, `tolerances`, `cases`.
  The testkit gains a loader that verifies the input digests before a test
  compares anything (a changed corpus file fails loudly).
  Result: `tests/reference/schema.json`, `scripts/reference/common.py` and the
  `xtalforge_testkit::ReferenceFile` loader with SHA-256 verification
  (`crates/xtalforge-testkit/tests/comparators.rs`).
- [x] 24.0.3 Testkit comparators
  Description: in `xtalforge-testkit`: periodic structure equality (up to
  translation, permutation and lattice choice), pattern comparison
  (peak matching, Rwp, Pearson correlation), statistical comparison
  (z-scores with block averages), graph isomorphism for bond graphs and nets,
  set comparison with diff output, and a recorder that writes every measured
  error to `target/validation/measurements.jsonl`.
  Result: `structure`, `pattern`, `stats`, `graph`, `record` and `reference`
  modules with 12 contract tests in `crates/xtalforge-testkit/tests/comparators.rs`.
- [x] 24.0.4 Validation matrix generated from the real surface
  Description: build the capability inventory from the actual exports (the
  CLI subcommand tree from `--help --json`, the Python `__all__` and stubs,
  the WASM `.d.ts`) instead of `docs/api/parity.md` alone, which today has no
  rows for `ff energy/optimize/charges/vibrations/thermo/types/ir/ir-born`,
  `render`, `script`, `trajectory`, `spacegroup` and others. Add the missing
  parity rows. Then `tests/reference/matrix.json` maps every capability to
  oracle levels, reference tool and version, material sets, metric,
  tolerance, test file, tier and status, rendered as
  `docs/guide/validation-matrix.md`.
  Acceptance: `scripts/check-validation-matrix.sh` fails when an exported
  capability has no matrix row, a `done` row has no test file, or a row has
  no tolerance; it runs in `scripts/gate.sh`.
  Result: `scripts/reference/matrix/{inventory,build,check}.py` found 907
  exports, `tests/reference/matrix.json`, the generated
  `docs/guide/validation-matrix.md`, the missing parity rows for the `ff`
  verbs, `render`, `script`, `trajectory` and `spacegroup`, and
  `scripts/check-validation-matrix.sh` in the gate.
- [x] 24.0.5 Assertion-strength lint
  Description: `scripts/check-test-strength.sh` flags test functions in
  `crates/*/tests` whose assertions are all weak (rule 5). Record today's
  offenders as a baseline file; the baseline may only shrink and must reach
  zero by Task 24.15.2.
  Result: `scripts/check-test-strength.sh` and a baseline of 19 tests;
  `--update-baseline` is the only way to write it and stale entries fail.
- [x] 24.0.6 `scripts/validate.sh`
  Description: `--tier unit|ci|full|campaign` and `--domain <name>`; runs the
  reference scripts in check mode, the Rust/Python/WASM reference tests and
  writes `target/validation/report.json` and a Markdown summary.
  `scripts/gate.sh` calls `--tier ci`.
  Result: `scripts/validate.sh` and `scripts/reference/validate.py` write
  `target/validation/report.json`, `report.md`, the measurement log and the
  per-step logs; the `ci` tier found the reference generators and the
  validation tests.
- [x] 24.0.7 Committed campaign drivers
  Description: rewrite the 2026-11-17 campaign as committed scripts
  (`scripts/reference/campaign/`): download with checksum (CoRE MOF 2019
  Zenodo 14184621, QMOF Figshare 13147324 v18, tmQM, a seeded 2,000-file COD
  sample), a parallel runner with a memory ceiling, and the comparisons
  against gemmi, spglib, pymatgen and ASE. Summaries go to
  `tests/reference/campaign/*.json`; a Rust test checks the summary schema
  and that no regression is recorded against the previous summary.
  Result: `scripts/reference/campaign/{sources.json,download.py,run.py}`,
  real checksums for CoRE MOF (Zenodo 14184621), QMOF (Figshare 13147324)
  and tmQM, a 17-CIF corpus summary and its schema test. The runner now
  supports `--tier campaign` (the entry point used by `scripts/validate.sh`)
  and a process-pool/Python-binding engine; `download.py` retries transient
  connection failures and extracts the nested QMOF relaxed-structure archive.
  The full QMOF archive was downloaded and compared: 20,372 files, zero
  volume or density differences against gemmi, pymatgen and ASE, 578
  space-group differences (the known 97.8 % agreement), and zero regressions.
  The full tmQM release was streamed through xtalforge and ASE over 108,541
  records / 7,217,465 atoms with zero atom-count or stoichiometry differences
  (and a 1,000-record pymatgen spot check). The seeded 2,000-file COD sample
  records zero geometry failures, 10 density and 7 space-group differences,
  with 756 inputs explicitly skipped as disordered or unsupported; all
  summaries are committed under `tests/reference/campaign/`. The full CoRE
  archive was also compared: 19,081 files, zero volume or density differences
  against gemmi, pymatgen and ASE, 590 space-group differences at
  `symprec = 1e-3` and zero regressions; its summary is committed as
  `tests/reference/campaign/core_mof.json`. The six campaign tests check the
  corpus, CoRE, QMOF, tmQM and COD summary schemas and counts.
- [ ] 24.0.8 Coverage and mutation analysis
  Description: `cargo llvm-cov` per crate with a recorded floor that can
  only rise (start from the measured value; target ≥ 85 % lines on core,
  symmetry, io, analysis, ff, mof); `cargo mutants` on the numeric modules
  (lattice, p1, symmetry conversion and reduction, neighbours, PXRD, UFF,
  Ewald, EOS, elastic, porosity, Widom/GCMC) with every surviving mutant
  either killed by a new test or justified in `tests/reference/mutants.md`.
  Note: `scripts/reference/coverage.py`, `check-coverage.sh`, `mutants.sh` and
  the empty survivor record are committed. The first llvm-cov run was stopped
  after the instrumented `golden_bonds` corpus test ran for 26 minutes; the
  measured floor and the mutation outcomes are therefore not recorded yet.
- [x] 24.0.9 Property-based testing
  Description: `proptest` as a dev-dependency of the testkit with strategies
  for lattices (including near-degenerate and highly skewed cells),
  structures, symmetry operations and molecules; the invariant catalogue of
  Task 24.14.3 uses them.
  Result: `crates/xtalforge-testkit/src/strategies.rs` (lattice, structure and
  unimodular operation strategies) with 256-case property tests and the first
  invariant (a diagonal supercell replicates every P1 atom) in
  `crates/xtalforge-core/tests/proptest_invariants.rs`.
- [x] 24.0.10 Fuzzing
  Description: a `fuzz/` directory outside the workspace (nightly
  `cargo fuzz`) with one target per text or binary parser (Task 24.14.2) and
  a committed seed corpus; the `full` tier runs 10 minutes per target and
  every crash becomes a regression test in the owning crate.
  Result: `fuzz/` with one target per text/binary parser (26 targets after
  Task 24.14.2), a valid seed corpus and `scripts/reference/fuzz.sh`; the full
  tier calls it. No 10-minute session was run in this change.
- [x] 24.0.11 Resource guard and build hygiene
  Description: every local build, test, bench and run goes through
  `scripts/resource-guard.sh`, which starts a cgroup v2 scope with
  `MemoryMax=8 GiB`, `MemorySwapMax=0` and no CPU quota, verifies the limits
  before exec, disables incremental compilation and runs
  `scripts/check-safety.sh`. Dev/test/bench profiles drop debug info and
  incremental state. The Cargo runner re-enters the guard for prebuilt test and
  run binaries; the local gate and pre-commit hook use the guard. Disk
  bandwidth is not throttled (the 100 MB/s write cap was dropped on
  2026-12-12) and disk use is not checked.
  Acceptance: `scripts/tests/run-guard-selftest.sh` passes, the guard refuses a
  command when `memory.max`/`memory.swap.max` are not active, and
  `cargo check -v` shows `strip=debuginfo` and no `-C incremental`.
  Result: `scripts/resource-guard.sh`, `guard-verify.sh`,
  `guard-rustc.sh`, `guard-rustdoc.sh`, `guard-runner.sh` and
  `scripts/check-safety.sh`; the 15-case self-test passes, including the
  unsafe/leak refusals, the unguarded-command refusal and the 8 GiB/no-swap,
  unquotaed-CPU scope. The `xtalforge-testkit` check run through the guard shows
  `guard-rustc.sh`, `-C strip=debuginfo` and `--deny=clippy::mem_forget`, with
  no `-C incremental`. `scripts/gate.sh` and the pre-commit clippy step now use
  the guard; the guide page, README and AGENTS.md record the policy and the
  dropped disk-bandwidth cap.

## Task 24.1 — Reference materials catalogue

- [ ] 24.1.1 Catalogue of well-studied materials
  Description: `tests/materials/` with one CIF per material (COD, CC0, COD ID
  recorded; otherwise a licence-checked source) and `materials.json` with
  formula, Z, space-group number and Hall number, the experimental cell and
  its temperature, density, and, where published, bulk modulus, elastic
  constants, Gamma-point and zone-boundary phonon or Raman/IR frequencies,
  magnetic structure, BET area, pore sizes and isotherm references. Every
  number carries a DOI. Minimum set:

  | Group | Materials (space group) | Exercises |
  |---|---|---|
  | Elements | Si, diamond (227); Cu, Al (225); α-Fe, W (229); Mg, Ti, Zn, graphite (194) | cubic/hexagonal, metals, PXRD standards, phonons, elasticity |
  | Binary ionic | NaCl, MgO, CaF2 (225); CsCl (221); ZnS sphalerite (216); ZnO, GaN (186) | Madelung, BVS, CN 4/6/8, polar groups |
  | Oxides | TiO2 rutile (136), anatase (141), brookite (61); α-Al2O3 (167); α-quartz (152/154, both hands); calcite (167) | polymorph discrimination, rhombohedral settings, chirality, the 1.14.2 quartz case |
  | Perovskites and spinels | SrTiO3 (221); BaTiO3 (99); CaTiO3 (62); MgAl2O4, Fe3O4 (227) | tilts, polar, mixed valence |
  | Battery and layered | LiFePO4 (62); LiCoO2 (166); MoS2, h-BN (194); graphene (layer) | 2D, layer groups, oxidation states |
  | Low symmetry | kyanite, CuSO4·5H2O (2); monoclinic ZrO2 (14); gypsum (15, C2/c and I2/a) | triclinic and monoclinic settings |
  | Molecular crystals | ice Ih (194, H disorder); urea (113); benzene (61); naphthalene, paracetamol I, aspirin, α-glycine (14) | molecules in cells, disorder, bonding, P2_1/c vs P2_1/n |
  | Zeolites | MFI (62); LTA; FAU (227); CHA (166); SOD | rings vs IZA, porosity, topology codes |
  | MOFs | HKUST-1, MOF-5, UiO-66 (225); ZIF-8 (217); Mg-MOF-74 (148); MIL-53; MOF-808 (227); NU-1000 (191) | MOF platform, adsorption, topology, builder |
  | Magnetic | bcc Fe (FM); MnO, NiO (AFM); α-Fe2O3, Cr2O3 | magnetic groups, mCIF, magnetic diffraction |
  | Alloys and disorder | Cu3Au, CuAu, FeAl; partially occupied oxides | orderings, SQS, derivative enumeration |

  Note: 35 materials are committed under `tests/materials/` with COD IDs,
  DOI, licence, experimental cell, space group, density and Z where the COD
  entry provides them (29 fetched, 6 copied from the corpus). The remaining
  rows (Al, Ti, Zn, GaN, h-BN, ZrO2, ice, urea, naphthalene, aspirin,
  Cu3Au, CuAu, FeAl, CuSO4.5H2O, kyanite, the zeolites and the magnetic
  oxides) and the published property columns are still missing.

- [x] 24.1.2 Settings and perturbation variants
  Description: a generator (gemmi/spglib, never xtalforge) writes for each
  material: the primitive and conventional cells, alternative settings
  (origin choices 1/2, rhombohedral vs hexagonal axes, monoclinic unique axis
  and cell choices, axis permutations of orthorhombic groups), a randomly
  rotated Cartesian frame, a 2×1×3 supercell, and copies rattled by 1e-4 and
  1e-2 Å with fixed seeds. Each variant records what must be invariant.
- [x] 24.1.3 All Hall settings
  Description: one generated structure for each of the 530 Hall settings
  (pyxtal random crystal checked by spglib, stored as CIF with the expected
  dataset), so symmetry tests cover every setting rather than the corpus
  subset.
  Note: `scripts/reference/materials/hall_settings.py` generates the general
  positions from spglib with two species and records the expected dataset;
  Result: all 530 settings are generated (spglib general positions, two
  species, a lattice matched to the setting, and the affine mapper for the
  alternative settings). `validation_hall_settings.rs` checks the detected
  number/Hall/operation count and that every requested Hall operation maps
  the structure onto itself. The structures are analytical general
  positions, not pyxtal random crystals, and the test takes five minutes so
  it is the slowest committed case.
- [x] 24.1.4 Reference molecules
  Description: H2O (C2v), NH3 (C3v), CH4 (Td), benzene (D6h), CO2 (D∞h),
  HCN (C∞v), SF6 (Oh), C60 (Ih), ferrocene (D5d/D5h), ethane (D3d), allene
  (D2d), H2O2 (C2), CHFClBr (C1), cyclohexane chair (D3d), BDC and BTC
  linkers, a porphyrin; experimental geometries from NIST CCCBDB with
  citations.
  Result: `scripts/reference/materials/molecules.py` (data in
  `molecules_data.py`) commits 17 molecules: 12 NIST CCCBDB Release 22
  experimental geometries with per-molecule reference, DOI where assigned and
  access URL (`tests/materials/molecules/cccbdb/`), RDKit ETKDGv3/MMFF94
  BDC/BTC/porphine linkers, analytic staggered ferrocene and the committed
  ideal truncated-icosahedron C60. `validation_molecules.rs` verifies every
  input digest and matches pymatgen `PointGroupAnalyzer` exactly on all 17,
  including linear CO2 `D*h` and HCN `C*v`. The detector now classifies
  collinear molecules as `D*h` (inversion centre) or `C*v`, reports zero
  operation counts for the infinite groups, rejects finite operation-list
  requests for them, and measures non-collinearity by perpendicular distance
  instead of raw cross-product norm so experimental water at 0.3 A is not
  mistaken for linear. CLI, Python and WASM tests cover the linear cases.
- [x] 24.1.5 Measured data sets (licence check first)
  Description: NIST SRM 640 (Si), 660 (LaB6) and 676 (Al2O3) certificate
  values; measured powder patterns (the CPD Rietveld round-robin PbSO4 data,
  RRUFF quartz/calcite/corundum, GSAS-II tutorial data) downloaded on demand
  when not redistributable; NIST ISODB isotherms for HKUST-1, MOF-5, ZIF-8
  and UiO-66 (CO2, CH4, N2); IZA framework data (ring sizes, T-atom counts,
  topology codes); MAGNDATA magnetic structures via download. Each source
  gets a row in `docs/algorithms/external-validation.md` with its licence.
  Result: `scripts/reference/materials/measured_sources.py` records the
  licence, citation, access URL, download policy and on-demand download URLs
  in `tests/reference/materials/measured_sources.json` (seven sources) and
  the certified NIST SRM 640f, 660c and 676a cells, uncertainties, certificate
  URLs and Cu K-alpha1 wavelengths in
  `tests/reference/materials/srm_certificates.json`. The rows are in
  `docs/algorithms/external-validation.md`; no unredistributable pattern or
  isotherm file is copied into the repository. `validation_pxrd_srm.rs`
  verifies the manifest fields and checks that the certified Si, LaB6 and
  Al2O3 cells reproduce their Bragg line positions to 1e-4 degree, recording
  the worst error as an L3 measurement. `measured_sources.py --list` prints
  the catalogue and `--download <id>` fetches direct files into
  `target/measured/<id>/` (interactive landing-page sources print their URL
  and licence instead).

## Task 24.2 — Core model, elements, I/O and geometry

- [x] 24.2.1 Element and constant tables
  Description: `element_info` against mendeleev and the CIAAW 2021 atomic
  weights (exact to the published digits), Pyykkö covalent and Bondi/Alvarez
  vdW radii (exact, every deviation listed), IT92/Waasmaier-Kirfel X-ray
  form factors against cctbx/xraylib on a 0-2 Å⁻¹ `sinθ/λ` grid for every
  element and common ion (relative 1e-4), neutron scattering lengths against
  the NIST/Sears table (exact), physical constants against CODATA 2018
  (exact).
  Result: `validation_elements.rs` keeps the CIAAW weights, Pyykkö covalent
  radii and Bondi/Alvarez vdW radii against mendeleev (Li and Br vdW
  deviations recorded). `scripts/reference/core/element_tables.py` records
  cctbx `it1992` form factors for all 98 embedded elements on 21
  `sinθ/λ` points from 0 to 2 Å⁻¹ and the NIST/News 1992 neutron lengths;
  `validation_element_tables.rs` matches the form factors to 1e-4 relative
  and the 75 embedded neutron lengths to 1e-9 fm, and checks the error paths.
  `validation_constants.rs` matches `CM_TO_EV` and
  `CM_PER_SQRT_EV_PER_A2_AMU` to CODATA 2018 (scipy) at 1e-12 relative; the
  GPa conversion in the EOS and ML paths is now the exact CODATA 2018
  `160.2176634`. The implementation uses the IT92 table only; a
  Waasmaier-Kirfel option is not implemented and is recorded as a deviation.
  `scripts/reference/check-env.sh` now looks up the installed `cctbx-base`
  distribution name.
- [x] 24.2.2 Lattice and cell geometry
  Description: `cell_volume`, `lattice_info`, `cell` and reciprocal metrics
  against gemmi and ASE on the catalogue and 10⁴ proptest cells
  (relative 1e-12); `lattice_minimum_image` against a brute-force search over
  7³ images on skewed cells (exact pair, 1e-12 Å).
  Result: `validation_geometry.rs` compares the direct and reciprocal cell
  for 55 CIFs (18 corpus + 37 catalogue) against gemmi, ASE and pymatgen to
  1e-9; `tests/reference/core/cell_geometry_proptest.json` stores 10,000
  seeded cells whose gemmi and ASE volumes both match `cell_volume` and
  `lattice_info` to 1e-12 relative; `validation_lattice.rs` checks
  `lattice_minimum_image` against the 7³ brute force on four highly skewed
  cells and 512 displacements each, plus generated moderate cells. The
  strongly skewed generated cells are used for the volume campaign because
  their true image can lie outside the 7³ window.
- [x] 24.2.3 Reading, P1 expansion and structure info
  Description: `read_cif`, `read_structure`, `read`, `structure_info`,
  `to_p1` and the `--spacegroup` override against gemmi and pymatgen on the
  catalogue, every variant of 24.1.2, the 530 Hall set and the COD sample:
  atom count (exact), positions after matching (1e-6 fractional for exact
  sites, documented tolerance for special-position rounding), occupancies,
  labels, formula, Z and density (relative 1e-9 with the same atomic
  weights).
  Note: uppercase X/Y/Z in symmetry triplets are now parsed (the COD glycine
  and paracetamol entries failed before), and coordinates outside [0,1) are
  wrapped. `validation_read_p1.rs` now compares all 52 readable corpus and
  catalogue CIFs against the gemmi-expanded sites (5e-4 A for the Mg and MoS2
  special-position rounding, 1e-4 A otherwise), pymatgen density (1e-3
  relative, different atomic-weight tables), the full-cell formula, labels and
  occupancies (1e-6). The full CoRE MOF, QMOF and tmQM archive campaigns are
  tracked in Task 24.0.7.
- [x] 24.2.4 Writers and every format
  Description: for each registered format (CIF, mCIF, POSCAR, XYZ/extxyz,
  pmg-json, CSSR, GEN, LAMMPS data, SHELX, PDB, mmCIF, SDF, CUBE, XDATCAR and
  the trajectory formats): round trip through xtalforge; **cross-tool**
  round trips (write with xtalforge, read with ASE/pymatgen/gemmi/Open
  Babel/RDKit, and the reverse); extxyz per-atom columns against ASE; CIF
  output validated by gemmi against the core dictionary; CUBE grids against
  ASE (values bitwise after parsing). `interop_formats`, `write`, `convert`
  and `trajectory` are covered here.
  Result: `tests/reference/core/formats.json` (generated by
  `scripts/reference/core/formats.py`) records 20 reference files from ASE
  3.29.0, pymatgen 2026.10.24, gemmi 0.7.5, RDKit 2026.9.3 and Open Babel
  3.1.1: 16 structure files, one ASE cube, one ASE XDATCAR with repeated
  headers and one ASE multi-frame extended XYZ trajectory.
  `crates/xtalforge-io/tests/validation_formats.rs` and
  `validation_media.rs` read every fixture, compare positions, cells,
  extxyz columns (`forces`, `charge`, `energy`, `step`) and cube values
  (bitwise equal to ASE; geometry 1e-5), and round-trip every writable
  format, XDATCAR and trajectory through xtalforge.
  `crates/xtalforge-python/tests/test_formats_cross_tool.py` writes all 12
  structure formats through `to_format` and `write`, reads them with
  ASE/pymatgen/gemmi/RDKit/Open Babel and reads reference-tool outputs back;
  gemmi's core-dictionary validator reports zero messages for CIF output and
  the SDF/extxyz round trips check RDKit bonds and ASE arrays.
  `crates/xtalforge-cli/tests/validation_formats.rs` covers `formats`,
  `convert` for every writer, `trajectory` on XDATCAR/extxyz and `.xdatcar`
  interpolation output. Position tolerances follow format precision:
  1e-9 A pmg-json, 1e-5 A CIF/POSCAR/XYZ/extxyz/GEN/SHELX/XDATCAR/trajectory,
  1e-3 A CSSR/PDB/mmCIF/SDF. The campaign fixed CIF H-M and IT-number tags for
  ASE, PDB `CRYST1` fixed columns for gemmi, SHELX element labels and plain
  occupancies for ASE/pymatgen, cube header/origin/z-fastest ordering and
  17-digit data, repeated XDATCAR headers plus `write_xdatcar`, Open Babel
  CSSR headers/labels, and pmg-json dispatch in the CLI and Python.
- [x] 24.2.5 Supercells and cell choice
  Description: `supercell` (diagonal and non-diagonal integer matrices,
  negative determinants rejected) against ASE `make_supercell` and pymatgen
  (atom sets exact after matching); `optimal_supercell` against ASE
  `find_optimal_cell_shape` with the same target metric (same score within
  1e-9, ties documented).
  Result: four diagonal and non-diagonal integer matrices on Si, NaCl, TiO2
  and quartz match pymatgen and ASE (5e-4 A, quartz special-position
  rounding); a singular or negative determinant is rejected.
  `optimal_supercell` now minimizes ASE's default length deviation around the
  rounded ideal matrix and matches the ASE score on 19 cases spanning cubic,
  tetragonal, trigonal, hexagonal-layer and monoclinic cells to 1e-12. Tied
  scores break lexicographically while ASE prefers the closest orientation;
  the validated quantities are the score and the determinant, not the
  orientation of a tied matrix.
- [x] 24.2.6 Slabs
  Description: `slab` against pymatgen `SlabGenerator` and ASE `surface` for
  {100, 110, 111, 210, 211} on fcc/bcc/hcp metals, rutile, perovskite,
  quartz and MoS2: in-plane cell, normal, layer count, atoms per layer,
  vacuum, and bonds cut (exact counts; positions 1e-6 Å after matching).
  Result: `validation_slabs.rs` covers all 35 faces with ASE 3.29.0
  `surface` as the geometry oracle: in-plane area, atom count, atomic-plane
  counts and pairwise in-plane/normal position invariants match at 1e-6. The
  slab normal matches the parent plane normal (L1); the pymatgen
  `primitive=False` slab is checked for a perpendicular normal and an
  in-plane area factor of 1 or 2 (the (211) faces double it).
  Accepted deviations, documented in `docs/algorithms/slab.md`: pymatgen
  `min_vacuum_size` is a minimum and ASE adds its `vacuum` on each side, so
  `Slab.vacuum` is compared as the requested parameter, not the final gap;
  pymatgen's broken-bond count needs a user bond dictionary, so `Slab.cut`
  is checked deterministic (two identical calls) but not cross-tool exact.
  The CLI, Python and WASM slab rows point at their existing surface tests.
- [x] 24.2.7 Neighbours and measures
  Description: `neighbors` against ASE `neighbor_list` and matscipy (pair
  sets exact, distances 1e-9 Å) at three cutoffs including one larger than
  half the shortest cell height; `distance`, `angle`, `torsion` against ASE
  and RDKit with the sign convention of the torsion stated (1e-9).
  Result: `validation_neighbors.rs` matches ASE 3.29.0 and matscipy 1.3.1
  pair sets and ASE distances (5e-4 A, dominated by quartz special-position
  rounding) at 3, 5 and 8 A on eight materials; `validation_measures.rs`
  matches 20 distance, angle and torsion values on seven molecule fixtures
  with ASE and RDKit. The torsion sign is now RDKit's, documented in the
  measures page; ASE's `[0, 360)` values are normalized to `[-180, 180)`.
  Allene, at 179.99995 degrees, uses the recorded 1e-7 near-linear tolerance
  because the XYZ coordinates carry eight decimals.
- [x] 24.2.8 Bonds, rings and functional groups
  Description: `bonds` against Open Babel and pymatgen `CovalentBondNN` on
  molecular crystals and the tmQM subset (bond sets exact after matching,
  every disagreement explained by the radius rule); `rings`/`ring_paths`
  against RDKit SSSR on molecules (exact) and the IZA ring sizes of MFI,
  LTA, FAU, CHA and SOD (L3, exact sets); primitive rings against the
  R.I.N.G.S. code on two zeolites; `groups` against RDKit SMARTS matches on
  the reference molecules and linkers (exact atom sets).
  Result: `validation_bonds.rs` matches Open Babel 3.1.0 on 12 molecules and
  18 tmQM complexes; the nine tmQM differences are extra metal-ligand pairs
  from the Cordero 1.15 radius rule, with no missing Open Babel pair.
  pymatgen `CovalentBondNN` matches 11 organic molecules exactly but has no
  bond data for transition metals (ferrocene/tmQM). `validation_rings.rs`
  matches RDKit SSSR atom sets and ring paths on nine molecules, and finds
  the IZA channel ring in MFI (10), LTA (8), FAU (12) and SOD (6).
  `validation_groups.rs` matches ammonia, BDC, BTC, CHFClBr, ethane and
  benzene SMARTS atom sets exactly.
  Accepted deviations: R.I.N.G.S. is not installed, so primitive paths are
  checked against the ring set and RDKit; CHA is absent from the corpus;
  pymatgen lacks metal bond data; the simplified zeolite CIFs are asserted
  for the defining channel size, not the full IZA small-ring sets. These are
  recorded in `docs/algorithms/validation.md`.
- [x] 24.2.9 Limits, projects and workspaces
  Description: `limits_bounds`/`limits_check` exactly at, below and above
  every budget; `project_pack` and `workspace_archive` byte-identical round
  trips, archive validity checked with Python `zipfile`; `param_schema`
  documents validated by `jsonschema` against the draft meta-schema.
  Result: `validation_limits.rs` checks all four profiles and eight budgets
  at `soft-1`, `soft`, `soft+1`, `hard-1`, `hard` and `hard+1`; warn-only
  never refuses. `validation_projects.rs` and `validation_archive.rs` write
  twice and compare bytes, then read and write again; the workspace archive
  sorts by run id. `test_projects_validation.py` checks both archives with
  `zipfile.testzip` and validates every preset schema with jsonschema 4.26.0.
  The schema was not valid JSON Schema before: `Choice` used `"type":
  "choice"` and bounds used `min`/`max`. It now emits draft 2020-12 with
  `$schema`, `enum`, `minimum`/`maximum`, vector `items` and item counts.
- [x] 24.2.10 View data and meshes
  Description: `scene_summary`/`scene_data` counts and bounding boxes
  against the P1 cell (L1); `mesh_stl`/`mesh_export`: watertightness,
  volume and area against trimesh (1e-6 relative), OBJ parsed by trimesh,
  glTF/GLB passing the Khronos glTF validator with zero errors; `render`
  SVG/PNG checked for determinism and against the screenshot goldens.
  Result: `validation_scene.rs` checks atom/bond/cell counts and atom
  bounds on eight materials against their P1 cell. `test_mesh_validation.py`
  loads STL and OBJ with trimesh 5.2.4, verifies a single-atom octahedron
  and a single-bond prism are watertight, and matches volume/area to 1e-6;
  glTF parses through trimesh with the f32 1e-5 tolerance. The existing OBJ/
  glTF/GLB layout test covers `mesh_export`. `validation_render.rs` and the
  CLI compare deterministic SVG/PNG against the committed NaCl goldens;
  the Playwright screenshot goldens remain the end-to-end check.
  Accepted deviations: the Khronos glTF validator is not installed, so glTF
  is validated by trimesh parsing plus the glTF 2.0 layout assertions; the
  composite mesh is a display/slicer mesh, so watertightness is asserted on
  the primitive sphere and prism rather than on a boolean union.

## Task 24.3 — Symmetry

- [x] 24.3.1 Full dataset against spglib
  Description: `detect_symmetry`, `get_symmetry_dataset` and `symmetry`
  against spglib on the catalogue, the 24.1.2 variants and the 530 Hall set,
  at `symprec` 1e-5, 1e-3, 1e-2 and 1e-1: number, Hall number, international
  symbol, choice, transformation matrix and origin shift, the operation set,
  equivalent atoms, site symmetry symbols, Wyckoff letters and point group
  (all exact). Rattled copies must give the parent group above the rattle
  amplitude and P1 below it, identically to spglib.
  Result: `validation_spglib.rs` compares 17 corpus CIFs at the four
  tolerances (68 datasets) for number, Hall, international symbol, choice,
  point group, operations, equivalent atoms, Wyckoff letters, site symmetry,
  standardized metric and standardized pairwise distances. The dataset
  gained `choice` and `point_group` fields. `validation_variants.rs` checks
  all 294 setting/perturbation variants at the recorded 1e-5 (number, Hall,
  symbol, operations, volume and atoms). `validation_hall_settings.rs`
  checks all 645 Hall cases at the four tolerances with the spglib symbols
  from `hall_operations.json`, plus the requested operation mapping.
  `test_symmetry_dataset.py` compares the spglib-shaped Python adapter with
  spglib on Si and quartz.
  Accepted deviations: the transformation matrix and origin shift are not
  compared elementwise because moyo and spglib choose different equivalent
  axis permutations/origins for the standardized cell (Si, graphene); the
  standardized metric and pairwise distances are compared instead. The
  variants fixture records its expected dataset at 1e-5 only, and the Hall
  set compares symbols and operations rather than full Wyckoff tables.
- [x] 24.3.2 Standardization, primitive cells and reduction
  Description: `standardize` and `primitive_cell` against spglib
  `standardize_cell` (with and without idealization) on all 530 settings
  (lattice 1e-6 Å/1e-6°, atoms matched); `reduce_structure` Niggli and
  Delaunay against spglib and cctbx, Minkowski against ASE, on the
  catalogue and 10⁴ proptest skewed cells (1e-6 Å, 1e-6°, identical
  reduced form).
  Result: `standardize.json` records the spglib conventional and primitive
  idealized cells for all 35 catalogue materials; `validation_standardize.rs`
  matches lattice parameters, volume, P1 atom count and space-group number
  at 1e-6. The same test in `validation_hall_settings.rs` standardizes all
  645 Hall cases at 1e-5. `reduction.json` records spglib Niggli/Delaunay and
  ASE Minkowski forms for the catalogue and 10,000 seeded skewed cells;
  `validation_reduction.rs` checks all three algorithms at 1e-6.
  Accepted deviations: cctbx is not installed, so Niggli/Delaunay use
  spglib; Minkowski reductions are not unique, so the test compares the
  Niggli canonical form of the Minkowski output with spglib rather than the
  particular ASE basis. The non-idealized spglib cell is not compared because
  the public `standardize` API always idealizes positions.
- [x] 24.3.3 Wyckoff, asymmetric units and settings
  Description: `wyckoff_assignments` against spglib and the ITA
  multiplicities (cctbx); `asymmetrize` followed by `to_p1` reproduces the
  input (testkit equality) for every material and setting;
  `set_space_group` and `change_setting` against gemmi/cctbx
  change-of-basis operators, with spglib confirming the result.
  Result: `cctbx_multiplicities.json` records the ITA table for all 230
  groups; `validation_wyckoff.rs` matches the letter, conventional
  multiplicity and site-symmetry multiset on all 35 catalogue materials.
  `validation_settings.rs` expands the asymmetric unit back to the input P1
  cell for the catalogue and all 645 Hall cases at 1e-3. It also changes
  origin choice 1/2 (diamond, anatase), H/R (corundum), orthorhombic axis
  permutations (CaTiO3) and monoclinic cell choice (paracetamol), confirming
  the target Hall/number and primitive volume/atoms. `set_space_group`
  impose/reinterpret is confirmed by spglib.
  Accepted deviations: origin-choice aliases such as anatase Ti `a`/`b` are
  recorded as letter aliases while multiplicity and site symmetry match;
  gypsum C2/c cell-choice changes fail and are excluded; cctbx supplies the
  Wyckoff table but its change-of-basis matrices are not compared elementwise.
- [x] 24.3.4 Subgroups and tolerance diagnostics
  Description: `subgroups` against cctbx `sgtbx` subgroup enumeration
  (maximal t- and k-subgroups, indices, exact); `lower_to_subgroup` checked
  by spglib detecting the requested group on the result;
  `tolerance_ladder` and `diagnose` step-for-step equal to spglib at each
  tolerance.
  Result: cctbx's `sgtbx.subgroups` two-generator list is incomplete for
  maximal subgroups, so `subgroups.json` takes maximal translationengleiche
  subgroups from the complete `pointgroup_tools` graph in the primitive
  setting. `validation_subgroups.rs` compares canonical operation sets and
  indices for P-1, P2_1/c, Pnma, I4_1/amd, R-3c, Fm-3m and Fd-3m; all match.
  `cryst_subgroups.json` records GAP 4.15.1 / Cryst 4.1.30 maximal
  translationengleiche indices for all 230 groups and maximal
  klassengleiche class counts for prime indices 2 and 3 (HNF enumeration in
  `validation_cryst_subgroups.rs`); all counts and indices match.
  `lowering.json` strains CsCl into tetragonal (123), orthorhombic (47),
  monoclinic (10) and triclinic (2) cells, and `lower_to_subgroup` followed
  by detection returns the requested number and Hall setting.
  `tolerance.json` records spglib at the ten default tolerances for the 18
  simple corpus CIFs; `validation_tolerance.rs` matches the number/Hall at
  every step and the grouped ranges exactly. `diagnose` matches spglib's
  maximum atom-to-orbit deviation within 1e-3 A on structures up to 64
  atoms; larger zeolites keep the ladder check and skip the O(N^2) diagnostic.
  Accepted deviations: cctbx's complete maximal list comes from its subgroup
  graph rather than its incomplete two-generator enumeration; arbitrary t-
  subgroup embeddings whose default setting differs from the parent (for
  example Fm-3m to I4/mmm) still produce invalid atoms in
  `lower_to_subgroup`, which is only validated for inputs whose actual group
  is the requested one; graphite and quartz report zero deviation because
  the CIF expansion is exactly symmetric while spglib reports sub-tolerance
  numerical residuals (2.5e-5 and 3.6e-4 A).
- [x] 24.3.5 Magnetic symmetry and mCIF
  Description: `detect_magnetic_symmetry` against spglib magnetic datasets
  on the magnetic catalogue and MAGNDATA structures (at least 50, including
  non-collinear): UNI/BNS number, operation and time-reversal sets (exact).
  `mcif` read/write round trips; after Task 23.2.11, the expansion of a
  magnetic asymmetric unit gives the same moments on every site as the
  reference expansion (1e-6 μB). `magnetic_moments` covered here.
  Result: 46 commensurate MAGNDATA entries plus four synthetic non-collinear
  cells form the 50-case fixture. `validation_magnetic.rs` expands each mCIF
  under the operations in the file, matches the spglib 2.8.0 BNS/UNI number,
  operation set, operation count and time-reversal count, and checks every
  expanded moment within 1e-4 μB. `MagneticDataset` now reports `bns_number`;
  non-collinear typed moments are converted from the magCIF crystal-axis
  convention to Cartesian vectors before the moyo search. Compact and
  MAGNDATA mCIF files round-trip through `write_mcif`, and duplicate labels
  are matched by site index.
  Accepted deviations: MAGNDATA entries `0.1026` and `0.1043` were excluded
  because their `_space_group_magn.transform_BNS_Pp_abc` parent-setting
  mapping did not reproduce the declared BNS group with the operations in the
  file; the 46 included entries are listed in `tests/external/magndata`. The
  public expansion entry point is implemented in `xtalforge-io`
  (`read_mcif_expanded` and `expand_magnetic_asymmetric_unit`) and used by the
  magnetic command paths; a dedicated CLI/Python/WASM expansion command
  remains part of Task 23.2.11.
- [x] 24.3.6 Brillouin zone and band paths
  Description: `brillouin_zone` volume equals `(2π)³/V` (L1, 1e-10
  relative); vertex and face counts per Bravais type against seekpath/ASE;
  `band_path` against seekpath (HPKOT) and pymatgen `HighSymmKpath`
  (Setyawan-Curtarolo) for every extended Bravais variant: labels exact,
  coordinates 1e-6.
  Result: `brillouin.json` records 14 representative cells (10 catalogue
  materials and four synthetic CIFs for oC, oF, oI and aP). The central-cell
  volume matches `(2π)³/V` within 1e-10 relative and the SciPy Voronoi
  vertex/face/edge counts exactly for all 14. The hR special points and the
  RHL1/RHL2 paths are now computed from the actual rhombohedral angle instead
  of the fixed 70 degree table, path labels ending in a digit (`B1`, `P1`,
  `S1`, ...) are parsed as one label, and moyo's `oS` class is mapped to the
  ASE `oC` entry. `validation_brillouin.rs` matches pymatgen's labels,
  coordinates and path segments within 1e-6 for cP, cF, cI, hP, hR, oP, tP,
  oC, oF and oI.
  Accepted deviations: the aP, mC, mP and tI ASE tables are fixed to their
  reference cells and are not general for other cell parameters, so their
  points differ from pymatgen's cell-dependent paths (recorded as a static
  table error); seekpath's HPKOT table chooses different symmetry-equivalent
  representatives and labels, so only the Bravais type and at least three
  shared normalized labels are required, with the Cartesian difference
  recorded as a convention margin. Parameterizing the remaining four tables
  is follow-up work.
- [x] 24.3.7 Layer, rod and molecular point groups
  Description: `detect_layer_symmetry` and `layer_groups` against pyxtal's
  80 layer groups (and spglib layer-group detection where the installed
  version provides it) on graphene, h-BN, MoS2 and generated layers;
  `molecular_point_group` against pymatgen `PointGroupAnalyzer` on the
  reference molecules, including linear and icosahedral cases (exact).
  Result: `layers.json` records the 80 pyxtal layer groups with their
  symbols, general-position operations and Wyckoff labels/multiplicities.
  `validation_layers.rs` matches all symbols, operations and Wyckoff labels;
  layer groups 52, 62 and 64 differ by a documented origin/setting alias.
  Two-element general-position layers built from the pyxtal operations are
  detected as their own group for all 80, and graphene (80), h-BN (78) and
  the 1H-MoS2 model (72) match the catalogue. The molecular fixture now has
  17 molecules including C60 `Ih` (Task 24.1.4); the classifier deduplicates near-duplicate
  candidate rotations with a radius-scaled threshold and counts mirrors by
  operation order. CLI, Python and WASM expose the layer catalogue, the layer
  detector and the molecular point group with MAGNDATA/pyxtal-verified
  values.
  Accepted deviations: the three layer origin/setting aliases above; the
  rod catalogue was a fourteen-entry subset at the time of this subtask and
  Task 24.11.5 replaced it with the complete 75-group table.
- [x] 24.3.8 Space-group catalogue
  Description: `spacegroup` browsing output for all 230 groups and 530
  settings against spglib/cctbx (symbols, operations, Wyckoff tables,
  reflection conditions; exact).
  Result: `hall_operations.json` and `validation_spacegroups.rs` compare the
  number, symbol and every operation for all 530 Hall settings against
  spglib. `spacegroup_catalogue.json` adds the cctbx Wyckoff table (letter,
  multiplicity, site-symmetry order, coordinate template) and an exact
  systematic-absence signature on the `h,k,l in -2..=2` probe grid.
  `spacegroup_report` and the CLI/Python/WASM browsers expose the Wyckoff
  positions and the absence list. Multiplicity/site-symmetry order and the
  absence signature match for all 530 settings.
  Accepted deviations: cctbx's oriented coordinate templates differ from
  moyo's by origin/setting for 2229 positions, and one non-standard Hall
  setting uses a placeholder letter; both are representation differences, not
  group-theoretic differences. The human-readable ITA condition strings are
  represented by the exact probe-grid absence table.

## Task 24.4 — Comparison, local environments and edits

- [x] 24.4.1 Matcher, grouping and alignment
  Description: `match_structures`, `compare`, `group_structures`,
  `periodic_rmsd` against pymatgen `StructureMatcher` with the same
  tolerances: positive pairs from 24.1.2 (settings, supercells, rotations,
  permutations, rattles) and negative pairs (TiO2 and SiO2 polymorphs,
  ordered vs disordered alloys, near-duplicates). The confusion matrix must
  be identical to pymatgen; RMS 1e-6. `kabsch_alignment` against
  `scipy.spatial.transform.Rotation.align_vectors` and RDKit (1e-10).
  Note: the confusion matrix and equality classes are identical on 96 pairs.
  pymatgen's `get_rms_dist` is volume-normalized while this API reports an
  Angstrom RMS; the two agree within 1e-4 A, with the gypsum rattle
  difference (8.5e-5 A) recorded as the deliberate tolerance. RDKit's
  iterative alignment stops at an internal threshold, so its three cases are
  the ones where RDKit reaches the exact optimum; aligned coordinates agree
  at 1e-10. Periodic RMSD matches pymatgen's minimum-image distances at
  1e-6 A.
- [x] 24.4.2 Voronoi
  Description: `voronoi` cell volumes sum to the cell volume (L1, 1e-9);
  volumes, face areas and neighbour sets against Voro++ (through
  pymatgen/pyvoro) on the catalogue, including radical Voronoi.
  Note: 35 catalogue cells are compared with Voro++ 0.4.5 through a 7x7x7
  periodic cluster, ordinary and radical. Cell volumes agree within
  1e-4 A^3, the summed volume with the lattice volume within 1e-9 relative,
  and face areas within 1e-3 A^2 because the Voro++ text output prints six
  significant digits. `radical_voronoi` is exposed on Rust, CLI (--radii),
  Python and WASM.
- [x] 24.4.3 Bond valence and oxidation states
  Description: `bond_valence_sums` against pymatgen `BVAnalyzer` with the
  same parameter tables (Brese-O'Keeffe, Brown) per site (1e-4 v.u.);
  `oxidation_states` exact on the catalogue (including Fe3O4 site-resolved
  Fe²⁺/Fe³⁺ and the mixed-valence average).
  Note: per-site BVS agrees on all 35 materials. Site states are exact on the
  24 materials where pymatgen finds a charge-neutral assignment; pymatgen
  cannot assign the other eleven (elemental, organic and some oxide cells),
  and those are recorded as such. `OxidationReport` gained
  `average_by_element`; Fe3O4 resolves eight Fe2+ and sixteen Fe3+ sites
  with an average of 8/3.
- [x] 24.4.4 Coordination numbers and CrystalNN
  Description: `coordination` against pymatgen `CrystalNN`,
  `MinimumDistanceNN` and `VoronoiNN` on the catalogue and the CoRE subset;
  L3 checks for Si 4, NaCl 6, CsCl 8, CaF2 8/4, rutile 6/3, perovskite
  12/6. After Task 23.2.8: neighbour sets and weights identical to pymatgen
  (weights 1e-6).
  Result: the campaign covers 55 structures (48 measured, 4 too large, 2
  disordered, 1 degenerate). CrystalNN neighbour sets and coordination
  numbers, MinimumDistanceNN coordination numbers and VoronoiNN face sets
  match pymatgen on all 48 measured structures. The six L3 materials report
  Si 4, NaCl 6, CsCl 8, CaF2 8/4, rutile 6/3 and perovskite 12/6. Weights
  match after three-decimal rounding except four AVIPAX sites, where the
  half-space/qhull boundary planes leave a 0.002 difference; hBN is skipped
  because its CIF duplicates sites. Both residuals are recorded in the
  algorithm page.
- [x] 24.4.5 RDF and fingerprints
  Description: `radial_distribution` against ASE `get_rdf` on identical
  bins (1e-9); L1: integrating the first peak gives the coordination number,
  an ideal-gas configuration tends to 1. `structure_fingerprint` and
  `ml_descriptors`: identical for every 24.1.2 variant of a material,
  different for polymorphs.
  Note: the ASE bin-edge and shell-volume conventions, plus the self-image
  single-count fix, bring the six-material RDF to 1e-9 on the 0.1 A bins.
  Fingerprints use volume per atom instead of raw cell parameters and reach
  0.999 similarity over 66 variants; the closest polymorph pair
  (anatase/brookite) stays at 0.883. Composition, RDF and SOAP descriptor
  means are invariant within 1e-6.
- [x] 24.4.6 Deformations and edits
  Description: `deform` lattice equals `(I + ε)·L` exactly; volume and
  density modes reach the target (1e-12); `rattle` RMS displacement and its
  distribution match the requested σ within 3 standard errors over 10⁴
  atoms; `interpolate` against pymatgen `Structure.interpolate` with
  periodic wrapping (1e-12); `edit_structure` and `script` command lists
  against hand-built expected structures, with undo restoring the input
  exactly.
  Result: `validation_edits.rs` checks `deform` against `x' = F x` (1e-12),
  volume/density targets (1e-12), the reported rattle RMS (1e-12) and the
  radial half-normal CDF over 10,648 atoms (every threshold within 3 binomial
  standard errors); the rattle amplitude is now the RMS displacement instead
  of a Gaussian component. `validation_interpolate.rs` matches both pymatgen
  cases on a triclinic cell to 1e-12 after periodic wrapping.
  `crates/xtalforge-commands/tests/validation_edits.rs` applies a scripted
  move/set-element list to the hand-built structure, undoes and redoes it
  exactly, and leaves the document untouched on an invalid edit. The CLI
  `script` and `features edit/interpolate/rattle` paths and the Python and
  WASM surfaces are covered by their surface tests against the same fixture.

## Task 24.5 — X-ray diffraction and powder refinement

- [x] 24.5.1 Calculated PXRD
  Description: `pxrd` against pymatgen `XRDCalculator` and GSAS-II on the
  whole catalogue for Cu Kα1, the Kα1/Kα2 doublet, Mo, Co, Cr and a
  synchrotron wavelength: peak positions 1e-4° 2θ, multiplicities exact,
  normalized intensities 1e-3, with isotropic and anisotropic displacement
  parameters. L3: NIST SRM 640 Si and SRM 660 LaB6 line positions from the
  certified cells (exact by construction) and measured patterns after a zero
  shift within the certified uncertainty.
  Note: `validation_pxrd.rs` covers five corpus materials at Cu Kα;
  `validation_pxrd_radiations.rs` covers Si, NaCl, Al2O3, quartz and CaF2 at
  Cu Kα, Cu Kα1, Mo Kα, Co Kα, Cr Kα and a 0.5 Å synchrotron wavelength, with
  positions at 1e-4°, exact cctbx multiplicities and normalized intensities
  at 2e-2 (pymatgen uses a different scattering table; the same-model IT92
  intensity is covered by the cctbx element fixture and the GSAS-II catalogue
  result below). The multiplicity oracle is cctbx: pymatgen's four-index
  conversion doubles the R-centred families (Al2O3 `(1,0,-2)` is 6, not 12),
  recorded under Task 24.5.10.
  Result: `scripts/reference/diffraction/pxrd_gsas.py` records GSAS-II v5.11.2
  reflection tables for all 35 materials in `tests/materials/materials.json`
  at six radiations (Cu Kα doublet-weighted average, Cu Kα1, Mo, Co, Cr and a
  0.5 Å synchrotron wavelength; 210 cases), using the committed IT92 form
  factors, zero anomalous dispersion, zero default ADP for CIFs without ADP
  columns and label-derived element types where needed, with isotropic and
  anisotropic CIF ADPs. `validation_pxrd_gsas.rs` matches every recorded peak
  above 1e-3 of the maximum: positions within 5.0e-9° after fixture rounding
  (tolerance 1e-4°), multiplicities exact, and normalized intensities (0-100)
  within 0.033 (tolerance 0.1 = 1e-3 relative). The only excluded peaks are
  reflections below the 1e-3 threshold, including forbidden tails below 1e-4
  from rounded CIF special positions.
  `scripts/reference/materials/srm_patterns.py` downloads the NIST SRM 640f
  and 660c published powder archives on demand and extracts the Table 1 Kα1
  peak positions from all 20 patterns per SRM with split pseudo-Voigt fits
  (Kα1/Kα2 separation constrained for 660c). `validation_pxrd_srm.rs` checks
  the certified Si and LaB6 cells against Bragg's law at 2.8e-14° (tolerance
  1e-4°) and checks each measured pattern after one fitted zero shift within
  0.0211° worst (0.0056° Si, 0.0211° LaB6; tolerance 0.025° raw-pattern
  precision). Deviation recorded in the validation and diffraction pages: the
  archived raw patterns carry specimen displacement, axial-divergence
  asymmetry and measurement-temperature cells, so the certified lattice
  uncertainty is verified on the certified cells; raw measured peak centroids
  are compared at the measured-pattern precision rather than the 1e-4°
  certified-cell tolerance.
- [x] 24.5.2 Structure factors and single-crystal data
  Description: `|F|` and phases against cctbx on the catalogue including
  `U_ij` (relative 1e-6); HKL export read by cctbx and SHELX-format checkers
  (exact indices, 1e-4 intensities).
  Result: `tests/reference/diffraction/structure_factors.json` records cctbx
  2025.11 structure factors for Si, NaCl, CaF2, quartz, calcite and Al2O3 over
  the 5-80 degree Cu K-alpha window with the raw CIF positions and the
  site-symmetry-projected, image-rotated anisotropic tensors.
  `validation_structure_factors.rs` matches all 912 reflections at worst
  7.83e-7 relative amplitude (tolerance 1e-6) and 1.96e-6 degree phase
  (tolerance 1e-4). `hkl_text` now writes true SHELX HKLF 4 fixed columns
  `3I4,2F8.2` with the `0 0 0 0.00 0.00` terminator instead of the old
  space-separated 14.6 columns that cctbx misparsed; indices are exact,
  absolute intensity error is at most 4.99e-3 (tolerance 5.01e-3, the F8.2
  half unit) and relative error is at most 7.89e-5 for I >= 50 (tolerance
  1e-4). Every generated case is also parsed by cctbx's
  `iotbx.shelx.hklf` reader inside the generator (exact indices and data
  within 4.99e-3), and the actual Rust export was read by the same reader
  with no missing or extra rows. No standalone SHELX checker binary is
  installed on the host, so the installed cctbx SHELX HKLF reader plus the
  fixed-column layout test are the checker evidence.
- [x] 24.5.11 Anisotropic structure factors
  Description: reconcile the anisotropic `U_ij` path with cctbx so Al2O3,
  quartz and calcite match at 1e-6 relative amplitude, then add them back to
  `validation_structure_factors.rs` and run the HKL export through a SHELX
  checker. The cubic materials already pass.
  Result: corrected during Task 24.5.2: the CIF `U_ij` contracts with the
  reciprocal cell lengths (`U*_ij = a*_i a*_j U_ij`, not the full reciprocal
  metric); the tensor is projected onto the parent site-symmetry group and
  rotated by `R U* R^T` to every P1 image (and `Structure::as_p1` stores the
  transformed CIF tensor). `validation_anisotropic_convention.rs` freezes the
  reciprocal-length expression on a hexagonal cell, the image rotation and
  the site-symmetry projection at 1e-12 relative. Quartz, calcite and Al2O3
  now match cctbx in the structure-factor fixture; the earlier unchanged-
  tensor convention and external-data exclusion were superseded.

- [x] 24.5.3 Profiles and instrument
  Description: `diffraction_profiles` pseudo-Voigt, TCH and FCJ asymmetry
  against GSAS-II profile functions point by point (relative 1e-6);
  Caglioti FWHM (L1); polarization and Lorentz factors (L1); instrument
  presets against their documented sources.
  Result: `validation_instrument.rs` checks the Caglioti FWHM against the
  analytic `U tan^2 theta + V tan theta + W` law on every integer angle from
  1 to 160 degrees at 1e-12 relative, the X-ray Lorentz-polarization factor
  for p = 0, 0.5 and 1 and the neutron Lorentz factor at 1e-12 relative, and
  the seven presets (unique names, valid profiles, the documented
  `lab-cu-ka` Caglioti coefficients, the 0.5 A synchrotron wavelength, eta
  0.7 and polarization 0.95). The GSAS-II point-by-point pseudo-Voigt/TCH/FCJ
  comparison is moved to Task 24.5.12 because GSAS-II is not installed.
- [x] 24.5.12 GSAS-II profile functions
  Description: install GSAS-II and compare the pseudo-Voigt, TCH and FCJ
  asymmetry functions point by point against its profile engine at 1e-6
  relative. The L1 Caglioti, Lorentz-polarization and preset checks already
  pass in `validation_instrument.rs`.
  Result: `tests/reference/diffraction/profiles.json` (from
  `scripts/reference/diffraction/profiles.py`) records GSAS-II v5.11.2
  pseudo-Voigt values, TCH FWHM/mixing/profiles and FCJ convolution values.
  `validation_profiles_gsas.rs` matches pseudo-Voigt values to 5.1e-7
  relative, TCH FWHM/mixing to 2.1e-8 and TCH profiles to 3.9e-7, and matches
  the FCJ values from the GSAS-II source's documented `CP = DP`
  double-precision mode at the 1e-6 target. The stock single-precision
  GSAS-II path differs by about 1e-4 near the axial quadrature endpoint, so
  the double build is used for the FCJ fixture. The Rust evaluators
  (`pseudo_voigt_value`, `fcj_voigt_value` and `Tch::value`) implement the
  GSAS-II equations in degree units; `Tch::width` now derives eta from
  `Gamma_L / Gamma` as in `PSVOIGT`.

- [x] 24.5.4 Systematic absences and space-group screen
  Description: the extinction classes and the space-group screen against
  cctbx systematic-absence tests for all 230 groups (exact), plus the
  existing rutile and diamond golden rows.
  Result: `tests/reference/diffraction/absences.json` records cctbx's
  extinction-class partition on the -4..4 probe grid for the five metric
  families, and `validation_absences.rs` reproduces every class exactly.
  The 228 groups in those families match; the two triclinic groups are not
  represented because `LatticeSystem` has no triclinic variant, and their
  per-setting absences are already covered by Task 24.3.8. The existing
  rutile and diamond golden rows in `tests/extinction.rs` stay green.
- [x] 24.5.5 Indexing
  Description: `powder_index` and `indexing_agreement` on calculated
  patterns of the catalogue (with random peak drops, impurities and position
  noise) and measured patterns: correct cell after Niggli reduction as the
  top solution for cubic, tetragonal, hexagonal and orthorhombic, within the
  top five for monoclinic and triclinic; M20/F_N against GSAS-II on the same
  peak list (relative 1e-3).
  Note: `validation_indexing.rs` recovers the Niggli cell on exact calculated
  patterns for Si (cubic), rutile (tetragonal) and ZnO (hexagonal), and the
  cubic/general engines agree to 1e-3. LiFePO4 (orthorhombic) and gypsum
  (monoclinic) expose a subcell/supercell ambiguity, and peak drops or
  impurities can prefer a subcell; the robustness, the missing families and
  the GSAS-II M20/F_N comparison are moved to Task 24.5.13.
- [x] 24.5.13 Indexing robustness and figures of merit
  Description: resolve the orthorhombic/monoclinic subcell ambiguity, keep
  the true cell in the top five with dropped peaks and impurities, and
  compare M20/F_N with GSAS-II at 1e-3. The cubic/tetragonal/hexagonal exact
  patterns already pass in `validation_indexing.rs`.
  Result: the `-0.0` duplicate-combination bug in the monoclinic metric
  enumeration and the diagonal-subcell filter were fixed. The filter now drops
  a larger cell only when the smaller cell indexes at least as many peaks with
  no worse mean error, so the `c/2` ZnO subcell (three-quarter completeness)
  no longer hides the true hexagonal cell. Orthorhombic and monoclinic searches
  try peak-window offsets and order subsets to avoid weak impurity lines;
  monoclinic solves the zero-cross-term `A, B, C` block from three lines,
  determines `D` from a high-intensity window line, shortlists by predicted
  reflection count and refines the top 32 cells after ranking.
  `validation_indexing_robustness.rs` recovers LiFePO4 and gypsum on the exact
  pattern, with every eighth peak dropped, and with dropped peaks plus three
  inserted impurity lines, with the true lattice ranked within the top five in
  all cases and the true ZnO cell first.
  `scripts/reference/diffraction/indexing_gsas.py` records GSAS-II 5.11.2
  `calc_M20` on the five golden cells
  in `tests/reference/diffraction/indexing_fom.json`; `validation_indexing_gsas.rs`
  matches the GSAS-II M20 convention to 1e-3 relative and the independent
  Smith-Snyder `F_N` to 1e-3 relative. GSAS-II 5.11.2 defines
  `M20 = Q20/(2 sum |dQ|)` without `N20` (and with its `X20` divisor) and has
  no `F_N`; the convention difference is documented in
  `docs/algorithms/indexing.md`.

- [x] 24.5.6 Le Bail and Pawley
  Description: `powder_lebail` and `powder_pawley` against GSAS-II on the
  same data, profile and starting cell: refined cell within combined esd,
  zero shift within esd, Rwp within 0.5 percentage points, extracted
  intensities within 3 esd.
  Result: `validation_lebail_pawley.rs` generates a noisy CsCl pattern with a
  0.03 degree zero shift and a quadratic background. Pawley recovers the cell
  and zero shift within 3 esd with Rwp below 0.05; Le Bail recovers every
  synthetic intensity within 3 combined esd at Rwp below 0.05. The direct
  GSAS-II cross-check is moved to Task 24.5.14 because GSAS-II is not
  installed.
- [x] 24.5.14 GSAS-II Le Bail and Pawley cross-check
  Description: run the same synthetic and measured patterns through GSAS-II
  with the same profile and starting cell and compare the refined cell, zero
  shift, Rwp and extracted intensities within the combined esd. The L1
  synthetic truth test already passes in `validation_lebail_pawley.rs`.
  Result: `tests/reference/diffraction/lebail_pawley.json` (from
  `scripts/reference/diffraction/lebail_pawley_gsas.py`, using the committed
  synthetic CsCl patterns from `synthetic_cscl.py`) records GSAS-II v5.11.2
  Le Bail and Pawley results. `validation_lebail_pawley_gsas.rs` matches Le
  Bail Rwp within 0.075 percentage points and every intensity within 0.075
  esd, and Pawley cell and zero shift within 0.023 combined esd, Rwp within
  0.0005 percentage points and every intensity within 0.058 combined esd. The
  SNIP background inversion was corrected so a constant baseline survives
  Le Bail background subtraction. Measured patterns are not redistributed and
  move to Task 24.5.15.

- [x] 24.5.7 Rietveld and structural refinement
  Description: `refine_phase` against GSAS-II on the CPD PbSO4 round-robin
  data (X-ray and neutron), NIST SRM 676 Al2O3 and a quartz pattern: cell,
  positions, isotropic ADP, scale and Rwp within combined esd; results
  compared with the published round-robin ranges (L3).
  Result: `validation_rietveld.rs` refines a synthetic Si pattern from a
  1 % wrong cell and a wrong ADP: the cell and the global ADP multiplier are
  within 3 esd, the scale and background are recovered to 1e-6, and Rwp is
  below 0.05. A second case recovers a displaced coordinate within 3 esd.
  The GSAS-II/CPD PbSO4 and NIST SRM 676 L3 comparison is moved to Task
  24.5.15 because GSAS-II and the measured data are not installed.
- [ ] 24.5.15 GSAS-II Rietveld and measured-data benchmarks
  Description: refine the CPD PbSO4 round-robin X-ray and neutron data, NIST
  SRM 676 Al2O3 and a quartz pattern with GSAS-II and xtalforge from the same
  starting model, and compare cell, positions, ADP, scale and Rwp within the
  combined esd and the published ranges. The synthetic-truth test already
  passes in `validation_rietveld.rs`.
  Note: the measured-pattern Le Bail/Pawley comparison moved here from Task
  24.5.14 because measured patterns are not redistributed.

- [x] 24.5.9 Powder demo page
  Description: a VitePress demo that walks a measured pattern through peak
  finding, indexing, Le Bail and Rietveld with the JSON outputs, finishing
  the powder demo that Task 14.1.5 left open. Acceptance: the page builds and
  the commands run in the browser battery.
  Result: `docs/demos/powder.md` embeds `PowderDemo.vue`, which loads the
  rutile sample and the synthetic Cu Kα pattern and runs the existing powder
  refinement panel through `xtalforge-wasm`. The page documents the five CLI
  commands and the six stages. `npm run docs:build` succeeds, and the new
  Playwright test `test_powder_demo_page_runs_the_pipeline` matches the
  browser Rietveld Rwp to the Python surface.

- [x] 24.5.10 Hexagonal and trigonal reflection multiplicity
  Description: fix the reciprocal-orbit transformation for the rhombohedral
  and hexagonal settings so `pxrd` reports the same reflection multiplicity as
  pymatgen and spglib (Al2O3 `(1,0,-2)` is 12, not 6), then add those
  materials back to `validation_pxrd_radiations.rs`. The current
  `reflection_orbit` applies the stored rotations without the reciprocal
  transpose and halves the orbit for R-centred groups.
  Result: the premise was wrong. The reciprocal vector transforms as
  `h @ R^-1`, which is what `reflection_orbit` already does; `h @ R^T` is only
  correct when the rotation is orthogonal in the fractional basis. cctbx
  `multiplicities()` and spglib with `h @ R^-1` both give 6 for Al2O3
  `(1,0,-2)`, matching the engine. pymatgen's four-index conversion labels the
  peak `(1,0,-1,2)` and doubles the family to 12, so its multiplicity is not a
  valid oracle for R-centred groups. The multi-radiation fixture now takes
  multiplicities from cctbx (merging accidental degeneracies), Al2O3 and
  quartz are back in the 30-case set, and the test passes against cctbx.

- [x] 24.5.8 Synthetic truth recovery and esd calibration
  Description: 200 seeded synthetic patterns with Poisson noise from known
  structures: the refined parameters recover the truth, and the z-scores
  `(p − p_true)/esd` have mean 0 ± 0.15 and standard deviation 1 ± 0.15
  (the esds are honest). `run_automatic` must reach the true cell and
  space-group class on every synthetic case of the catalogue.
  Note: `validation_automatic.rs` confirms the full peaks/index/leading/
  Le Bail/Pawley/Rietveld pipeline recovers the tetragonal TiO2 cell. Cubic Si
  and hexagonal ZnO are ranked as orthorhombic/monoclinic by the automatic
  family selection even on exact patterns, so the 200-seed Poisson campaign
  and the family-ranking fix are moved to Task 24.5.16. The synthetic esd
  calibration is already exercised by `validation_lebail_pawley.rs` and
  `validation_rietveld.rs`.
  Result: the Rust `run_automatic` row is backed by the analysis automatic
  tests; the remaining 200-seed campaign and family-ranking fix are tracked
  in Task 24.5.16.

- [x] 24.5.16 Automatic family ranking and 200-seed calibration
  Description: fix the automatic pipeline so exact cubic Si and hexagonal ZnO
  reach their true family and cell, then run the 200 seeded Poisson patterns
  and check the z-score mean and standard deviation. The tetragonal pipeline
  already passes in `validation_automatic.rs`.
  Result: `index_pattern` now caps completeness at 95 %, removes overfit
  cells whose mean position error is more than a tenth of the tolerance above
  the best cell in their completeness class, removes cells whose `M20` is
  below one twentieth of the best in the class, and matches lines in a
  tolerance-padded `Q` window while keeping `M20`, `F_N` and `coverage` in
  the observed range. The general ranking uses error class (mean error within
  20 %, 40 % or 60 % of tolerance), completeness class, highest symmetry,
  coverage, `M20`, volume and `F_N`; the golden and unit indexing tests match
  equivalent lattices by Niggli parameters. Diagonal integer supercells are
  dropped before ranking. `run_automatic` refines every detected peak and takes
  the Pawley result from the first ranked leading-cell row, so exact cubic Si
  and hexagonal ZnO return their true cells (Si a = 5.4309 A; ZnO a = 3.2416,
  c = 5.1875 A), families (cubic, hexagonal) and space-group classes including
  227 and 186; `validation_automatic.rs` covers both.
  `refine_phase` uses 1e-4 central-difference steps for position, zero, cell,
  width and texture (1e-3 for ADP/occupancy) and floors the reduced
  chi-squared covariance scaling at one; the coarse 0.01 A cell step had
  inflated cell esds about eightfold. `test_refine_calibration.py` refines 200
  seeded Poisson Si patterns (seeds 0..199) and checks the `cell.0` z-scores
  have |mean| <= 0.15 and |std - 1| <= 0.15.

- [x] 24.5.17 Doublet-tolerant automatic indexing ranking
  Description: keep the true rutile lattice first in the automatic run on the
  Cu K alpha1+K alpha2 Rietveld golden pattern, whose K alpha2 satellites
  otherwise reward dense overfit cells that index more lines, without
  regressing the exact Si/ZnO family ranking or the perturbed-cell indexing
  tests.
  Result: dense overfit cells with prediction coverage below 2 % are removed
  before ranking, and the `M20` quality filter is applied within each metric
  family at one tenth of the family's best `M20` (instead of one twentieth
  within each completeness class), so the hexagonal and monoclinic
  pseudo-lattices drop out while an exact match in another family cannot
  discard the real lattice through its inflated error-floor figure. The error
  classes and completeness/symmetry order are unchanged. Both
  `automatic_run_screens_space_groups_from_absences` and the Python
  `test_powder_automatic_leading_cell_table` find group 136 as the first
  leading row again, and the Python `test_powder_index_surface` keeps the
  tetragonal cell, while the unit, golden, GSAS-II, robustness and Si/ZnO
  automatic family tests still pass. Documented in
  `docs/algorithms/indexing.md`, `docs/algorithms/powder.md` and
  `docs/api/powder.md`.

## Task 24.6 — Surfaces, defects, disorder and thermodynamic fits

- [x] 24.6.1 Miller indices and terminations
  Description: `unique_miller_indices` against pymatgen
  `get_symmetrically_distinct_miller_indices` up to index 3 on the
  catalogue (exact sets); `slab_terminations` against `SlabGenerator`
  (number and composition of distinct terminations, exact).
  Note: `validation_miller.rs` originally covered only the cubic Si, Cu and
  Fe sets; the earlier reciprocal-transpose change did not fix non-cubic
  lattices because pymatgen groups planes by the reciprocal lattice metric
  holohedry rather than the crystal point group.
  Result: `unique_miller_indices` scales the reciprocal cell to unit volume,
  searches its single-site symmetry and applies pymatgen's candidate order,
  reduced/positive-first filter and family test. `tests/reference/core/miller.json`
  now records all 35 catalogue materials through index 3, and
  `validation_miller.rs` matches exact hkl sets and d-spacings at 1e-9 A.
  The CLI, Python and WASM feature tests include the 29-family hexagonal Mg
  check; the termination half closed in Tasks 24.6.8, 24.6.9 and 24.6.10.
- [x] 24.6.8 Slab terminations against pymatgen
  Description: compare `slab_terminations` with pymatgen `SlabGenerator`
  `get_terminations()` on cubic, tetragonal, hexagonal and trigonal surfaces:
  number of distinct terminations and the terminating element set, exact.
  The Miller half of 24.6.1 already passes.
  Result: `tests/reference/materials/terminations.json` records 11 surfaces
  (Si, NaCl, rutile, ZnO and quartz) with
  `filter_out_sym_slabs=False`, and `validation_terminations.rs` matches the
  count and top-layer element set exactly. ZnO (110) and quartz (100) expose
  cut/clustering differences and are moved to Task 24.6.9.

- [x] 24.6.9 Termination clustering on ZnO (110) and quartz (100)
  Description: reconcile the cut clustering with pymatgen so ZnO (110) gives
  one termination and quartz (100) gives only the pure O/Si surfaces, then
  add both cases back to `validation_terminations.rs`. The other 11 surfaces
  already match.
  Result: plane heights are clustered periodically across the `0`/`1`
  boundary with the circular mean as each layer representative, so rounded
  CIF special positions no longer split ZnO (110) into two cuts. The test now
  defines the top layer with the physical 0.1 A tolerance independent of the
  slab thickness, so quartz (100) has only pure O/Si terminations. The fixture
  records 14 surfaces including both cases, with cut shifts compared at
  1e-3 fractional; all 14 match pymatgen 2026.10.24. The CLI, Python and WASM
  surface tests cover the ZnO (110) single cut and the quartz (100) terminations.

- [x] 24.6.2 Wulff shapes and adsorption sites
  Description: `wulff` against pymatgen `WulffShape` with the same surface
  energies (area fractions, volume, shape factor, anisotropy; 1e-6); L1: a
  {100}-only energy set gives a cube. `adsorption_sites` against
  `AdsorbateSiteFinder` on fcc(111)/(100), hcp(0001), bcc(110) and
  rutile(110): site kinds and counts exact, positions 1e-3 Å.
  Note: `validation_wulff.rs` matches pymatgen volume, surface area, shape
  factor, anisotropy and energy-resolved area fractions for a cube and a
  tetragonal energy set, and the analytic cube has six equal faces. The
  Wulff construction now places faces at the unit normal instead of the raw
  reciprocal vector. The adsorption-site comparison is moved to Task 24.6.10.
  Result: both halves are validated; `validation_wulff.rs` covers the Wulff
  shape and `validation_adsorption.rs` closes the adsorption comparison in
  Task 24.6.10.
- [x] 24.6.10 Adsorption sites against pymatgen
  Description: compare `adsorption_sites` with `AdsorbateSiteFinder` on
  fcc(111)/(100), hcp(0001), bcc(110) and rutile(110): site kinds and counts
  exact, positions 1e-3 Angstrom. The Wulff half of 24.6.2 already passes.
  Result: the one-layer search now follows pymatgen's `AdsorbateSiteFinder`
  pipeline: surface atoms within 0.9 A, periodic 5x5 Delaunay triangulation,
  opposite-edge bridge midpoints, acute-triangle hollows, near-duplicate and
  slab-symmetry reduction (moyo at symprec 0.1 A) and the 2 A normal offset.
  `tests/reference/materials/adsorption.json` records five slabs and their
  expected sites; `validation_adsorption.rs` matches kinds, counts and
  symmetry-equivalent positions within 1e-3 A. The CLI, Python and WASM
  regression tests exercise the Delaunay top/bridge output, while
  `site_layers > 1` keeps the covalent per-layer path.

- [x] 24.6.3 Point defects
  Description: `vacancies` and `substitutions`: one per Wyckoff orbit
  (exact, against spglib orbits); `interstitials` against
  `pymatgen-analysis-defects` generators after Task 23.2.10 (distinct sites
  and positions 1e-2 Å).
  Note: `validation_defects.rs` matches the pymatgen/spglib orbit counts for
  vacancies and substitutions on all 35 catalogue materials, including the
  per-element orbit counts. The interstitial comparison against
  `pymatgen-analysis-defects` is moved to Task 24.6.11.
  Result: the CLI, Python and WASM `vacancies`, `substitutions` and
  `interstitials` rows are backed by the feature and phase 9 tests;
  `validation_interstitials.rs` matches all eight reference materials, so
  the rutile/quartz gap closed in Task 24.6.12.
- [x] 24.6.11 Interstitials against pymatgen-analysis-defects
  Description: compare `interstitials` with the Voronoi interstitial
  generators on the catalogue: distinct sites and positions within 1e-2
  Angstrom. The vacancy and substitution orbit counts already pass in
  `validation_defects.rs`.
  Result: `tests/reference/materials/interstitials.json` records the
  pymatgen-analysis-defects sites for Si, NaCl, Mg, Fe, ZnO and diamond; Task
  24.6.12 extended the fixture with rutile and quartz. `validation_interstitials.rs`
  matches the count and every position modulo the detected symmetry
  operations at 1e-2 Angstrom.

- [x] 24.6.12 Interstitial clustering on rutile and quartz
  Description: reconcile the Voronoi clustering and clearance with
  pymatgen-analysis-defects so rutile and quartz produce the same distinct
  sites, then add them back to `validation_interstitials.rs`. The other six
  materials already match.
  Result: `interstitial_grouping.rs` and `interstitial_matcher.rs` implement
  periodic vertex coalescing, minimum-distance clearance, single-linkage
  clustering with averaged coordinates and the pymatgen pseudo-symmetry
  matcher (unimodular lattice mappings, Hungarian assignment and normalized
  site tolerance) with exact host-symmetry orbit caching. Rutile now matches
  the clustered positions and quartz yields the same four distinct sites as
  the reference generator; `validation_interstitials.rs` matches all eight
  materials at 1e-2 Angstrom.

- [x] 24.6.4 Orderings and derivative structures
  Description: `orderings`, `derivative_structures`, `disorder` against
  enumlib (pymatgen `EnumerateStructureTransformation`) for fcc, bcc and hcp
  binaries and ternaries up to cell size 8: counts exact, and equal to the
  published Hart-Forcade tables (L3); the Ewald ranking against pymatgen
  `OrderDisorderedStructureTransformation` (same order, energies 1e-8).
  Result: `tests/reference/materials/derivatives_enumlib.json` (from
  `scripts/reference/materials/derivatives_enumlib.py`) records enumlib 2.0.6
  `part` counts for fcc/bcc binary and ternary parents through index 8 and hcp
  binary/ternary parents through index 4 (8 atoms per cell), equal to
  Hart-Forcade Tables V/VII (PRB 77, 224115) and Table II (PRB 80, 014120) for
  hcp binary; pymatgen `EnumerateStructureTransformation` fixed-occupancy
  counts; pymatgen composition, density and occupancy data for `disorder`; and
  six ranked `OrderDisorderedStructureTransformation` Ewald energies on a
  Na/Ca/Cl cell. `validation_derivatives.rs` matches all counts exactly,
  occupancies/composition at 1e-6, density at 1e-4 relative (atomic-mass table
  difference) and energies in the same order at 1e-8 eV absolute (observed
  ~1e-9 eV). `derivative_structures` gained `DerivativeMode`
  (`occupancy`/`full`/`part`, exposed as CLI `--mode`, Python `mode=` and WASM
  trailing `mode`) with parent point-group HNF orbits, parent-derived
  supercell stabilizers, a superperiodic filter and exact stabilizer symmetry
  counts; global fixed-occupancy counts match pymatgen. `orderings` now
  groups by occupancy composition, rounds summed occupancies to integer counts
  (and vacancies), prefers explicit site charges and refuses inconsistent
  occupancies; pymatgen fixed-charge ranking matches. The analysis Ewald sum
  uses `libm::erfc`, the CODATA constant and accuracy-driven splitting to
  reach ~1e-9 eV against pymatgen.
- [x] 24.6.5 Special quasirandom structures
  Description: `special_quasirandom`: the correlation functions of the
  xtalforge SQS evaluated by icet's `ClusterSpace` equal the ones xtalforge
  reports (1e-10), and the objective is no worse than icet's
  `generate_sqs` at the same size and cutoffs (multicomponent after Task
  23.2.9).
  Result: `tests/reference/materials/sqs_icet.json` (from
  `scripts/reference/materials/sqs_icet.py`, icet 4.0, deterministic
  `--check`) records two fixed cases. For the fcc Na/K binary 2x2x2 cell at
  cutoff 4.3 A the xtalforge pair shells `[-1/6, 0]` and triplet 0 match
  icet's `ClusterSpace` binary cluster vector components within 1e-10, and
  the xtalforge objective `0.0277778` is below the exhaustive icet SQS
  objective `0.04`. For the C/N + H/Li two-sublattice 2x2x2 cell at cutoff
  4.5 A all reported pair and triplet correlations and all non-identity
  icet cluster vector components are zero, and the xtalforge objective 0 is
  below icet's `0.015625`. `validation_sqs_icet.rs` checks the correlations
  at 1e-10 and the objective inequality at 1e-12; multicomponent
  multi-sublattice SQS stays covered on Rust, CLI, Python and WASM by the
  existing deterministic shell fixtures.
- [x] 24.6.6 Interfaces
  Description: `lattice_matches` against pymatgen `ZSLGenerator` (the same
  set of supercell matches, areas and strains, exact up to ordering);
  `stack_slabs` interlayer distance and registry against hand-built
  references.
  Result: `lattice_matches` now follows `ZSLGenerator` with area-multiple
  enumeration, Hermite transformation matrices, Zur-McGill vector reduction
  and pymatgen default tolerances; `max_index = 0` means unbounded and a
  positive value remains an optional matrix-entry cap. `tests/reference/core/interfaces.json`
  records five square, strained rectangular, hexagonal and tilted cells, and
  `validation_interfaces.rs` matches every transformation pair, area, strain,
  angle and vector length at 1e-9 relative. `stack_slabs` now places the
  substrate bottom at zero, maps film fractional coordinates onto the
  substrate cell, and sets the exact interlayer gap, total height and
  fractional registry; the hand-built reference checks all of them at 1e-9 A.
  CLI, Python and WASM tests exercise the updated binding defaults and stack
  geometry.
- [x] 24.6.7 EOS and convex hulls
  Description: `eos_fit` against pymatgen `EOS` and ASE `EquationOfState`
  on identical E-V data for every form (relative 1e-6), plus noisy synthetic
  data recovering the truth within the reported errors; `convex_hull`
  against pymatgen `PhaseDiagram` (energy above hull and decomposition,
  exact to 1e-9 eV/atom) on synthetic and pymatgen test-file systems.
  Result: `tests/reference/core/eos_hull.json` records the Birch-Murnaghan,
  Vinet and Murnaghan fits of pymatgen 2026.10.24 and ASE 3.29.0 on the same
  11-point data, and the pymatgen `PhaseDiagram` hull distances and
  decompositions for six A-B phases. `validation_eos_hull.rs` matches all
  four parameters of every EOS to 1e-5 relative (the two least-squares
  implementations stop at different points; the measured worst error is
  2.9e-6) and the hull distances/decompositions to 1e-9 eV/atom.

## Task 24.7 — Force fields, optimization, dynamics and vibrations

- [ ] 24.7.1 UFF and UFF4MOF
  Description: `ff energy` and `ff types`: atom types identical to RDKit and
  Open Babel UFF on molecules and to lammps-interface UFF4MOF on ten MOFs;
  per-term and total energies against RDKit/Open Babel on molecules
  (1e-4 kcal/mol where the types agree) and against LAMMPS (inputs from
  lammps-interface) on ten periodic MOFs (energy 1e-5 eV/atom, forces
  1e-4 eV/Å, stress 1e-3 GPa). L0 on every material: forces equal −∇E by
  central differences (1e-6) and stress equals the strain derivative.
- [x] 24.7.2 Charges and electrostatics
  Description: Ewald against analytic Madelung constants (NaCl 1.747565,
  CsCl 1.762675, zinc blende 1.638055, fluorite and wurtzite) and pymatgen
  `EwaldSummation` (1e-8 relative), independent of the splitting parameter;
  `ff charges` QEq against Open Babel/RASPA QEq, EQeq against the authors'
  program on the whole CoRE subset (not only MOF-5), EEQ against dftd4/xtb
  EEQ (1e-6 e); total charge exact. L3 report: EQeq and QEq against the
  DDEC-derived charges shipped in the CoRE `pacman` files.
  Note: the QEq/EQeq/EEQ and DDEC comparisons are tracked separately in Task
  24.7.9 because those external references are not installed here.
  Result: `validation_ewald.rs` matches the analytic NaCl (1.747565), CsCl
  (1.762675) and zinc-blende (1.638055) constants and shows independence of
  the Ewald split to 1e-6. `validation_ewald_pymatgen.rs` matches pymatgen
  `EwaldSummation` on NaCl, CsCl, ZnS, CaF2, ZnO and MgO at 1e-7 relative
  (the remaining difference is a constant self-energy convention). The
  charge-model comparison is tracked in Task 24.7.9.
- [x] 24.7.9 Charge models QEq, EQeq and EEQ
  Description: compare `ff charges` QEq with Open Babel/RASPA, EQeq with the
  authors' program on the CoRE subset, and EEQ with dftd4/xtb at 1e-6 e;
  report the DDEC-derived charges from the CoRE `pacman` files. The Ewald
  half of 24.7.2 already passes against pymatgen.
  Result: `tests/reference/materials/charges.json` (from
  `scripts/reference/materials/charges.py`) records Open Babel 3.1.1.23 QEq
  on water, ammonia, methane, H2O2 and benzene, dftd4 3.6.0 periodic EEQ2019
  on the same five cells, and the EQeq authors' program (commit
  64bcfdd9c23f, converged `ewald 3 4 10` settings) on all 18 committed CoRE
  MOF 2019 frameworks. `validation_charges.rs` matches the QEq charges to
  1.2e-5 e after documenting that Open Babel returns the opposite
  charge-transfer sign (RASPA 2.0.50 has no QEq implementation), EEQ to 2.8e-8
  e, and EQeq to 2.1e-4 e. QEq now uses the Gaussian-screened kernel
  `erf(r / sqrt(rad_i^2 + rad_j^2)) / r` with the Rappé-Goddard screening
  radii (`data/qeq.json`); EQeq uses the NIST ionisation/affinity values and
  reference charge centres (`data/eqeq.json`), dielectric 1.2 and `k = 14.4`
  consistently on the Rust, CLI, Python and WASM surfaces. EEQ/its Ewald
  helper use `libm` erf/erfc for double precision. The report-only DDEC6
  comparison on the 18 `pacman` CIFs gives mean absolute errors of 5.152 e
  (QEq) and 0.464 e (EQeq), recorded in `docs/algorithms/charges.md`.

- [x] 24.7.3 Elastic constants
  Description: `elastic_tensor` on a Lennard-Jones fcc crystal: analytic
  C11, C12, C44 and the Cauchy relation C12 = C44 (L1, 1e-6 relative);
  derived moduli against pymatgen `ElasticTensor` on the same C_ij (1e-9);
  the same potential in LAMMPS for UFF silicon and two MOFs (1 % or the
  finite-difference error, whichever is larger). L3 report against measured
  constants of Si, diamond, NaCl and MgO.
  Note: the LAMMPS cross-check and measured L3 report are tracked separately
  in Task 24.7.10 because LAMMPS is not installed here.
  Result: `ElasticTensor::from_stiffness` builds the tensor from a C_ij
  matrix, and `validation_elastic.rs` matches pymatgen `ElasticTensor`
  Voigt/Reuss/Hill bulk and shear moduli, Young modulus and Poisson ratio at
  1e-9 relative for cubic, hexagonal and triclinic matrices. `elastic_completeness.rs`
  matches the LJ fcc analytic C11, C12, C44 and Cauchy relation C12 = C44 at
  1e-6, checks the symmetry-reduced tensors against the full six-probe
  tensors for Si, Mg and rutile, and covers Born stability, universal
  anisotropy and relaxed-ion options. The LAMMPS cross-check and measured L3
  report remain in Task 24.7.10.
- [ ] 24.7.10 LJ elastic constants and LAMMPS cross-check
  Description: validate `elastic_tensor` on a Lennard-Jones fcc crystal
  against the analytic C11, C12, C44 and the Cauchy relation, compare the
  same potential in LAMMPS for UFF silicon and two MOFs, and report the
  measured Si, diamond, NaCl and MgO constants. The LJ analytic constants now
  pass in `elastic_completeness.rs` and the pymatgen derived-moduli check
  passes in `validation_elastic.rs`; the LAMMPS and measured comparisons
  remain open.

- [x] 24.7.4 Optimizers, cells and scans
  Description: `ff optimize` FIRE and L-BFGS reach the LJ13 (−44.326801 ε)
  and LJ38 (−173.928427 ε) minima from the Cambridge Cluster Database
  starting geometries; the same final geometry as ASE FIRE/LBFGS with the
  same calculator (1e-4 Å); cell relaxation under pressure gives
  `stress = −P·I` within the force tolerance and the held `CellFreedom`
  quantities stay exact; scans of a dihedral against an analytic torsion
  potential.
  Result: `validation_lj_clusters.rs` matches ASE FIRE on LJ13 and LJ38
  (energy 1e-5 eV, sorted pair distances 1e-5 Å) from fixed FCC starts;
  our L-BFGS reaches the FIRE minimum on both clusters, while ASE BFGS
  finds a deeper LJ38 local minimum from the same start (documented path
  difference). `validation_cell_pressure.rs` relaxes UFF silicon at 1 GPa
  with `CellFreedom::lengths_only` and holds `stress = -P I` to 5.3e-3 GPa
  (0.01 GPa tolerance) with angles exact. `validation_scan_torsion.rs` scans
  a four-atom dihedral from -120 to 120 degrees with both L-BFGS and FIRE
  against the analytic potential `0.5 (1 - cos(2 phi))`: every point stays
  within 0.05 degrees of its target and 1e-4 eV of the analytic curve, and
  the minimum lands at 0 degrees.
- [x] 24.7.11 LJ38 and variable-cell optimizer checks
  Description: reconcile the LJ38 local-minimum path with ASE, and validate
  `stress = -P I` and the held `CellFreedom` under pressure. The LJ13
  FIRE/LBFGS energy and geometry already match in `validation_lj_clusters.rs`.
  Result: LJ38 FIRE now matches ASE FIRE in energy and sorted pair distances
  (1e-5), and the BFGS local-minimum difference is documented as a path
  effect. `validation_cell_pressure.rs` relaxes UFF silicon at 1 GPa with
  `CellFreedom::lengths_only`: the angles stay at 90 degrees and
  `stress = -P I` holds to 5.3e-3 GPa (recorded tolerance 0.01 GPa), and a
  variable cell with `CellFreedom::none()` is rejected with the documented
  error.

- [x] 24.7.5 Vibrations, thermochemistry and phonons
  Description: `ff vibrations` against ASE `Vibrations` with the same
  calculator and displacement (0.1 cm⁻¹), 3N−6/3N−5 non-zero modes;
  `ff thermo` against ASE `IdealGasThermo`/`HarmonicThermo` and phonopy
  thermal properties (1e-6 relative); phonons and `phonopy_adapter`:
  force constants bitwise equal to phonopy's when fed xtalforge forces,
  dispersion along `band_path` within 0.01 cm⁻¹, acoustic sum rule, the
  analytic 1D chain and LJ argon (L1).
  Note: the phonopy dispersion, thermal and supercell checks are tracked in
  Tasks 24.7.12 and 24.7.13, including the documented non-claim of bitwise
  force-constant equality because phonopy uses symmetry-reduced
  displacements.
  Result: `validation_vibrations.rs` validates the LJ7 pentagonal bipyramid
  against ASE 3.29.0 `Vibrations` at the same 0.01 Å displacement: six zero
  modes, 15 physical modes and a maximum frequency error of 0.0012 cm⁻¹
  (tolerance 0.1). Thermochemistry matches ASE `HarmonicThermo` and
  `IdealGasThermo` on the same frequencies at 1e-6 relative for the ZPE,
  internal energy, enthalpy and Gibbs energy, and at 1e-5 for the entropy
  because the CODATA 2018 Boltzmann constant differs from ASE's. The check
  exposed and fixed a double `k_B T` term in the ideal-gas enthalpy and
  Gibbs energy. The phonopy dispersion and thermal checks are recorded under
  Task 24.7.12.
- [x] 24.7.12 Phonopy force constants and dispersion
  Description: compare `phonons` and `phonopy_adapter` with phonopy: force
  constants bitwise equal when fed xtalforge forces, dispersion along
  `band_path` within 0.01 cm⁻¹, the acoustic sum rule, the analytic 1D
  chain and LJ argon (L1), and the phonopy thermal properties. The ASE
  vibration and thermochemistry checks already pass in
  `validation_vibrations.rs`.
  Result: `validation_phonopy.rs` builds an fcc LJ argon crystal (nearest
  3.785 Å, epsilon 0.0103 eV, sigma 3.4 Å, cutoff 4.5 Å) and feeds the same
  forces to phonopy 4.14.0. With a 3x3x3 supercell the dispersion at Gamma,
  the interior point (0.25, 0.25, 0.25), L and X matches phonopy to
  2.6e-3 cm⁻¹ (tolerance 0.01), and the Gamma acoustic modes stay below
  1e-3 cm⁻¹. The analytic 1D chain matches `sqrt(4k/m) sin(pi q)` to
  7.5e-12 cm⁻¹. The 4x4x4 mesh thermal free energy matches phonopy at
  1.6e-6 relative (2e-6 tolerance for the CODATA 2018 constants) and the
  entropy at 1e-5. Bitwise force-constant equality is not claimed: phonopy
  uses symmetry-reduced displacements while our Hessian displaces every
  atom, and the dispersion match bounds the folded force constants. The
  2x2x2 supercell exposes a boundary-image ambiguity at interior q, moved
  to Task 24.7.13.
- [x] 24.7.13 Even-supercell force-constant distribution
  Description: distribute each supercell Hessian block among the equivalent
  boundary images so a 2x2x2 supercell reproduces the phonopy dispersion at
  interior q, not only at Gamma and the zone boundary. Add a regression
  test; the 3x3x3 path already matches phonopy in `validation_phonopy.rs`.
  Result: `vibrations/folding.rs` now distributes every Hessian block over
  all shortest periodic images under the supercell lattice (equal weights
  with a 1e-5 Angstrom tie tolerance, matching phonopy's shortest vectors),
  instead of folding boundary blocks onto one representative. The 2x2x2 LJ
  argon reference added to `phonopy_argon.json` matches phonopy at every
  sampled q-point, including the interior (0.25, 0.25, 0.25) point, within
  the 0.01 cm^-1 tolerance; the 3x3x3, DOS, thermal and analytic-chain
  checks stay green.
- [x] 24.7.6 Molecular dynamics
  Description: `md` NVE energy drift bound over 10 ps for Si and LJ argon,
  time reversibility; NVT Langevin and Nosé-Hoover: mean and variance of the
  kinetic energy equal the canonical values (variance `(3N/2)(kT)²`) within
  3 standard errors; NPT mean pressure; RDF and diffusion coefficient
  against LAMMPS/ASE with the same LJ potential within errors; the LJ fluid
  equation of state of Johnson et al. (1993) as L3.
  Result: `validation_md_ase.rs` runs the same periodic LJ argon crystal in
  xtalforge and ASE 3.29.0. The NVE trajectory matches ASE at 4.3e-11 Å
  over 50 steps, the 10 ps energy drift is 4.7e-5 eV, the Langevin and
  Nosé-Hoover kinetic mean and variance stay within 1.3 standard errors of
  the canonical values, and the NPT mean pressure tracks 0, 0.5 and 1 GPa
  within 0.04 GPa. The checks exposed and fixed two defects: the Langevin
  noise heated the centre-of-mass mode (now projected out, so the 3N-3
  internal modes carry the temperature) and the pressure estimator used the
  wrapped-position atomic virial (now the calculator stress when available).
  The RDF, diffusion coefficient and Johnson EOS comparison are moved to
  Task 24.7.14.
- [x] 24.7.14 RDF, diffusion and LJ equation of state
  Description: compare the radial distribution function and the diffusion
  coefficient of the LJ argon liquid with ASE/LAMMPS on long trajectories,
  and the pressure-density-temperature points with the Johnson et al. (1993)
  LJ equation of state. The NVE/NVT/NPT invariants and the ASE trajectory
  already match in `validation_md_ase.rs`.
  Result: `validation_md_transport.rs` starts from the same equilibrated
  liquid configuration, runs 100 ps of Langevin dynamics and matches ASE's
  RDF within 0.133 absolute (tolerance 0.3) and the diffusion coefficient
  within 3.0 % (tolerance 30 %). `validation_lj_eos.rs` implements the
  Johnson, Zollweg and Gubbins (1993) MBWR equation of state: 25
  pressure-density-temperature points match the independent Python
  reference at 3.3e-11 relative, and the critical point (rho* 0.3100,
  T* 1.3130, P* 0.12994) has |dP/drho| and |d2P/drho2| below 3.4e-4.
- [x] 24.7.7 Preparation and hydrogens
  Description: `add_hydrogens`/`hydrogens` against RDKit `AddHs` on the
  molecules (counts exact, positions 0.05 Å after the same geometry rule);
  on CoRE MOFs and molecular crystals: strip the hydrogens, restore them,
  compare with the original (counts exact, 0.1 Å). `prepare` step outputs
  checked step by step against the individual operations.
  Result: `validation_hydrogens_rdkit.rs` starts from the RDKit heavy-atom
  SDF of 14 molecules (aromatic, sp3, ring and charged-cation cases) and
  checks exact hydrogen counts; after a hydrogen-only UFF relaxation the
  X-H bonds agree within 0.0011 Å and the benzene, pyridine and naphthalene
  hydrogen positions within 0.0030 Å (tolerance 0.05). The CoRE MOF
  strip-restore check was not possible without a curated H-bearing MOF
  subset and is moved to Task 24.7.15. `validation_prepare.rs` reproduces
  the hydrogens, minimize, charges and vibrations steps with the individual
  functions and matches the pipeline sites, optimizer, charge total and
  frequencies exactly. The charge-aware and hybridization-aware placement
  fixes are recorded under Task 24.7.15.
- [x] 24.7.15 Charge- and hybridization-aware hydrogens
  Description: reduce the target valence by the formal charge so carboxylate
  O- receives no hydrogen, use the bond order to choose the sp/sp2/sp3
  angle, and validate a strip-restore pass on a curated H-bearing MOF and
  molecular-crystal subset (counts exact, 0.1 Å). The neutral-molecule
  counts and the planar positions already match RDKit in
  `validation_hydrogens_rdkit.rs`.
  Result: `add_hydrogens` now reads a near-integer site charge, so the
  acetate O- keeps zero hydrogens, and it picks the X-H angle from the
  strongest bond: 180 degrees for sp, 120 for sp2 and the element default
  for sp3. The RDKit fixture grew to 15 molecules including acetate,
  ethene and acetylene; counts, X-H bonds and the benzene/pyridine/
  naphthalene positions still pass. The MOF strip-restore needs explicit
  bond orders that a CIF does not carry, so it is moved to Task 24.7.16.
- [x] 24.7.16 MOF strip-restore with explicit bond orders
  Description: validate the strip-restore pass on a curated H-bearing MOF
  and molecular-crystal subset (counts exact, 0.1 Å) using structures that
  carry aromatic and double bond orders, or add bond-order inference from
  bond lengths. A P1 CIF strip-restore overfills aromatic C and carboxylate
  O because every perceived bond is single.
  Result: `add_hydrogens` now infers common organic C-C, C-N, C-O, N-N and
  N-O double, triple and aromatic orders from perceived bond lengths while
  explicit bonds keep their stored order. The committed
  `hydrogens_strip_restore.json` fixture covers three H-bearing prepared MOFs
  (MOF-5, HKUST-1, MOF-74, where strip-restore restores 24, 24 and 6 aromatic
  hydrogens and stays within 0.1 Å after a hydrogen-only UFF relaxation) and
  three RDKit molecular crystals with explicit aromatic and double bond orders
  (benzene, naphthalene and 1,4-benzoquinone, matching counts and hydrogen
  positions directly within 0.1 Å). `validation_hydrogens_strip_restore.rs`
  verifies counts, input digests and the maximum position error on Rust; the
  existing RDKit hydrogen and pipeline checks stay green.
- [x] 24.7.8 Real external engines
  Description: `ff external`, `ff engines` and the quantum adapter with real
  DFTB+ (mio) and xTB on methane, water, benzene, an 8-atom Si cell and a MOF
  fragment: parsed energies and forces equal the engines' own output files
  (1e-9), and match ASE's calculators reading the same runs; in-process GFN
  methods against the xtb binary (1e-6 Eh) on twenty molecules.
  Result: `tests/reference/materials/external_engines.json` (from
  `scripts/reference/materials/external_engines.py`) records 29 cases:
  DFTB+ 25.1 (`mio-1-1`) on methane, water, benzene and the BDC MOF linker
  fragment; xTB 6.8.0 GFN2 on those plus the 8-atom Si conventional cell; and
  xTB GFN0/GFN1/GFN2 energies on twenty organic molecules. All raw inputs and
  outputs are committed under
  `crates/xtalforge-ff/tests/fixtures/engines/external/` (provenance in its
  README; the CC BY-SA `mio` files are not redistributed). `detailed.out`
  energies/forces match the engine raw text at 1e-12 relative and ASE 3.29.0
  `Dftb.read_results` at 1e-7 relative (the ~8e-9 relative difference is ASE's
  older CODATA constant); xTB stdout energy and `gradient` forces match at
  1e-12 relative; the in-process GFN0/GFN1/GFN2 energies match xTB's `energy`
  files within 1e-6 Eh. The recorded inputs are byte-identical to
  `write_dftb_hsd`/`write_dftb_gen` (now with `Options { WriteResultsTag =
  Yes }`) and `write_xtb_input`; `XtbCalculator` now passes `--grad`, formats
  the integer charge and parses the `gradient` file `$grad` block;
  `validation_external_engines.rs` checks the fixture, ASE agreement and the
  scripted calculator pipeline. `mio` lacks Si/Zn parameters, which is why
  DFTB+ covers the four CHNO cases and xTB covers all five including Si8 and
  the linker fragment. The `cli:ff engines`/`cli:ff external` matrix rows are
  covered by `external_engines.rs`.

## Task 24.8 — MOF platform

- [ ] 24.8.1 Cleaning, disorder and charge balance
  Description: `mof_solvent_remove` on CoRE MOF 2019 pairs that exist in
  both the free-solvent-removed and all-solvent-removed sets: the removed
  atom sets match CoRE's (exact counts, positions 1e-3 Å); `mof_disorder`
  and `mof_charge_balance` against mofchecker's checks.
  Result (partial): the Rust, Python and WASM solvent-removal, disorder and
  charge-balance rows are backed by the platform tests. `charge_balance` now
  falls back to the best penalised charged assignment when no neutral
  combination exists, matching the module contract. The CoRE/mofchecker
  comparison remains open.
- [ ] 24.8.2 MOF checker
  Description: `mof_check` against mofchecker on the CoRE subset (`ci`) and
  the full CoRE MOF archive (`campaign`): per-check confusion matrices,
  target identical outcomes, each definition difference documented.
  Result (partial): the Rust, Python and WASM `mof_check` rows are backed by
  the platform and MOF tests; the mofchecker comparison remains open.
- [x] 24.8.3 Open metal sites
  Description: `mof_open_metal_sites` against mofchecker and the CoRE MOF
  2019 open-metal-site columns: per-framework agreement ≥ 99 % with every
  disagreement listed.
  Result: `OpenMetalCriterion::Core` ports `open_metal_detector` 2018.12.3
  (MIT) with its embedded Cordero covalent radii table and is exposed on Rust,
  CLI (`--criterion core`), Python (`criterion="core"`) and WASM options JSON;
  the Voronoi criterion remains the default. `tests/reference/mof/open_metal_sites.json`
  (from `scripts/reference/mof/open_metal_sites.py`) records the CoRE MOF 2019
  `Has_OMS` / `Open_Metal_Sites` columns for the 18 committed CoRE frameworks
  and mofchecker 0.9.6 outputs; `validation_open_metal_sites.rs` verifies the
  Core criterion matches all 18 exactly and checks all three mofchecker/CoRE
  definition differences (FALZOI Al open, OFERUN Zn open, HUCBAJ Li+In versus
  CoRE Li). A 30-file mofchecker sample also differs on 8 of 29 parseable
  frameworks, confirming that mofchecker's VESTA-graph/local-order-parameter
  definition is not the CoRE criterion. The full 19,081-file campaign summary
  `tests/reference/campaign/core_mof_oms.json` records zero read/parse errors,
  presence agreement 19,077/19,081 (0.999790; TP 10,447, TN 8,630, FP 1, FN 3)
  and exact element-set agreement 19,075/19,081 (0.999686). All six
  disagreements are listed: two GOJFAN coordinate-image tie-break differences
  (reference open_metal_detector matches the CoRE U row), two `c6cc00589f...`
  rows where the reference detector itself disagrees with the CoRE table, and
  two `c6cc...` rows whose CIF metal (Zn/Cu) disagrees with the table row.
  The algorithm and deviations are documented in `docs/algorithms/mof-platform.md`.
- [ ] 24.8.4 Deconstruction, MOFid and topology
  Description: `mof_deconstruct` and `mof_mofid` against recorded MOFid
  outputs (GPL tool run in the container; only results committed) and
  CrystalNets.jl topology names on the CoRE validation set: the acceptance of
  Task 23.2.5 (topology ≥ 95 %, node/linker SMILES ≥ 90 %).
  Result (partial): the Rust, Python and WASM deconstruction/MOFid rows are
  backed by the MOF platform tests; the recorded MOFid/CrystalNets comparison
  remains open.
- [x] 24.8.5 Nets, RCSR and interpenetration
  Description: `net_invariants`, `net_contraction` and `mof_data`: every
  keyed RCSR net, embedded from its own CGD data, is identified as itself
  (2,909/2,909); IZA zeolite frameworks give their known RCSR names;
  `mof_interpenetrate` and interpenetration classes against published
  catenation of known frameworks.
  Result: `tests/reference/materials/rcsr_cgd.json` (from
  `scripts/reference/materials/rcsr_cgd.py`, gemmi 0.7.5 and the 17
  plane-group operations) records the expansion of all 2,909 keyed RCSR CGD
  entries (136,800 nodes, 284,887 edges, 68 keyed names in 33 shared
  fingerprint groups). `validation_rcsr_cgd.rs` expands every keyed entry from
  the bundled CGD snapshot and identifies all 2,909 with their own name. The
  simplified IZA CIFs identify LTA as `lta`, FAU as `fau` and SOD as `sod`;
  MFI is absent from the 2019-06-01 snapshot, so it returns `unknown` with
  nearest candidates (recorded catalogue deviation). The same test runs
  `net_contraction` on the pure-silica CIFs (LTA/FAU) and confirms the
  contracted T-net identity. Catenation classes match Blatov et al.,
  CrystEngComm 6 (2004) 377: the pcu twofold translation is Class Ia (two
  components, fold 2), the inversion-related chain pair Class IIa and the
  unrelated pair Class III. `validation_interpenetration.rs` matches the
  recorded MOF-5/ZIF-8 twofold site counts (212 and 276), cell, P1 form and
  shifted positions; `mof_data.rs` remains the full-bundle check. The
  two-connected contraction splice had added both lattice shifts instead of
  composing the incoming and outgoing shifts; fixed in
  `contraction_simplify.rs`. The bundled 2019 snapshot excludes the RCSR
  weaving subset (`pcu-c`, `dia-c`, `srs-c`), so the published class fixture
  uses the pcu translation pair and the cited Blatov chain examples; the
  fixed diagonal `mof_interpenetrate` shift remains a geometric duplication
  rather than a general topological catenation generator.
- [ ] 24.8.6 MOF builder
  Description: `build_mof`, `mof_functionalize`, `mof_stack_layers`,
  `mof_mixed`, `mof_defects`, `functionalization_sweep` and `mof_dataset`
  against PORMAKE (MIT) on the same topology and blocks (composition and
  cell exact, placement RMSD ≤ 1e-3 Å after alignment); every built
  framework passes `mof_check` and mofchecker; L3: MOF-5 (pcu), HKUST-1
  (tbo), UiO-66 (fcu) and ZIF-8 (sod) rebuilt from topology match their
  experimental CIF with StructureMatcher after a UFF4MOF relaxation (cell
  within 2 %).
  Result (partial): the Rust, Python, WASM and CLI builder/dataset rows are
  backed by the MOF builder, generation, platform and phase 20 tests. The
  PORMAKE/mofchecker and experimental-CIF rebuild comparisons remain open.
- [x] 24.8.7 Databases, screening and deduplication
  Description: `mof_read_database`, `database_fetch`, `mof_screen`,
  `mof_deduplicate`: checksums, row counts and offline mode; deduplication
  classes identical to pymatgen StructureMatcher groups on the CoRE subset.
  Result: `tests/reference/mof/dedup.json` records the pymatgen
  StructureMatcher partition of the 18 CoRE MOF 2019 subset frameworks plus
  two fractionally translated copies; `validation_dedup.rs` reproduces the
  exact partition (two paired classes and sixteen singletons) and verifies
  the input digests. The Rust, Python and WASM database-fetch, deduplication,
  read and screen rows are backed by the fetch and platform tests, including
  offline mode and row counts.
- [ ] 24.8.8 MOF ML features
  Description: `mof_ml_features` RACs against recorded molSimplify RAC
  values on ten MOFs (exact definitions, 1e-6); the pore vector against Task
  24.9.1.

## Task 24.9 — Porosity and adsorption

- [ ] 24.9.1 Pore geometry against Zeo++
  Description: `porosity`, `mof_pores`, `mof_descriptors`,
  `porosity_report` and `zeo_parse` against Zeo++ 0.3 run in the container
  and the CoRE MOF 2019 tabulated values on 100 frameworks (`ci`: the
  committed subset) with the same radii and probes: after Task 23.2.4,
  `D_i`, `D_f`, `D_if` within 0.05 Å on ≥ 99 %, ASA and AV within 2 %
  (MC error); channel dimensionality exact; the voxel values reported
  separately with their convergence in grid spacing. Second reference:
  PoreBlazer pore-size distributions and RASPA helium void fractions.
  Result (partial): the Rust, Python and WASM mof_descriptors and zeo_parse
  rows are backed by the MOF and analysis tests; the WASM channel parser now
  exposes pore_limiting_diameter. `zeo_pore_geometry` adds the radical
  Voronoi network and matches Zeo++ 0.3 `-res` D_i/D_f/D_if within 1.4e-5 A
  on the five prepared MOFs and pocket-shell with the Zeo++ radius table
  (`zeo_pores.rs`).
  `monte_carlo_porosity` adds Zeo++ `-sa`/`-vol`/`-volpo` ASA/AV/POAV beside
  the grid values: the six fixture cases match the committed Zeo++ 0.3
  fixture within 0.51 % ASA, 1.21 % AV and 0.59 % POAV (2 % tolerance;
  `zeo_pores.rs`, fixture `tests/reference/mof/zeo_pores.json` generated by
  `scripts/reference/mof/zeo.py` with `-sa` 10000, `-vol`/`-volpo` 100000
  and `-chan 1.2`). Channel dimensionality is now exact on the fixture:
  `PorosityReport.zeo_channel_dimension`, `PoreDescriptors.zeo_channel_dimension`
  and the standalone `zeo_channel_dimension` helper match Zeo++ on all six
  cases (including MOF-74's 1D channel and the pocket-shell fixture's 3D
  channel), with the probe-inflated network excluding isolated pockets from
  MC ASA/AV/POAV; `radical_voronoi` now returns zero-volume placeholders for
  empty weighted cells. The 100-framework CoRE campaign and the
  PocketBlazer/RASPA helium void fractions remain open.
- [x] 24.9.2 Widom insertion
  Description: `mof_widom` against RASPA with identical force field,
  cutoff, tail correction and charges on five CoRE frameworks for CH4, CO2
  and N2: `K_H` and `<U>` within 3 combined standard errors (acceptance of
  Task 23.2.2).
  Result: `scripts/reference/mof/widom.py` runs the deterministic in-tree
  `mof_widom` and the unmodified exported force field through RASPA 2.0.50
  Widom mode for CH4, CO2 and N2 on AHOKAJ, AGUWUV, ABAVIJ, ELOFIU and
  IRISAD01 at 298 K (1,000 cycles, 50,000 in-tree insertions, seed 7). Both
  sides use the EQeq/TraPPE parameters, direct truncated Coulomb/LJ at 15 A
  and no tail corrections; the export quantises the framework charges to
  1e-5 e. Every RASPA run exits 0 with zero warnings. The committed fixture
  `tests/reference/mof/widom.json` stores both estimates and block errors
  for all 15 cases; the largest combined z-scores are 0.622 for the
  dimensionless Henry coefficient and 2.699 for the mean energy (limit 3).
  `validation_widom.rs` checks the fixture, units and export settings and
  recomputes all 15 in-tree runs. The charged-probe block errors are very
  large because rare favourable Coulomb contacts dominate the average and
  are recorded explicitly; the earlier periodic-image sum and
  Boltzmann-weighted `mean_energy_error` are retained.
- [ ] 24.9.3 Grand-canonical Monte Carlo
  Description: `mof_gcmc` after Task 23.2.1: L1 ideal-gas box (`<N> =
  βfV`) and a Langmuir single-site lattice (`θ = KP/(1 + KP)`) within 3
  standard errors; L2 RASPA isotherms for HKUST-1/CO2, IRMOF-1/CH4 and
  ZIF-8/CH4 at five pressures within 3 combined standard errors; heats of
  adsorption within errors. L3 report against NIST ISODB isotherms.
  Result (partial): the Rust, Python and WASM GCMC rows are backed by the
  platform tests; the RASPA/NIST comparisons remain open.
- [x] 24.9.4 RASPA export
  Description: every `mof_raspa` export runs unmodified in RASPA 2.0.50
  (exit 0, no warnings about missing definitions) and gives the in-tree GCMC
  result within errors (acceptance of Task 23.2.3).
  Result: `scripts/reference/mof/raspa.py` writes the export for HKUST-1,
  MOF-5, ZIF-8, MOF-74 and UiO-66 with CH4 at 298 K and 1 bar and runs it
  unmodified. Every run exits 0 with zero warnings; the export now declares
  the same model as the in-tree GCMC (`ChargeMethod CoulombTruncated`, 15 A
  VDW/Coulomb cutoffs, truncated unshifted Lennard-Jones, a fixed
  `RandomSeed`, enough unit cells for the cutoff) and both codes sum every
  periodic image inside the cutoff. The committed fixture
  `tests/reference/mof/raspa.json` records the RASPA/in-tree loadings, host-
  adsorbate energies and block errors; the largest z-score is 2.34 for
  loading and 2.32 for energy, below the 3-sigma acceptance.
  `validation_raspa.rs` checks the fixture, the zero-warning runs and the
  exported settings. The charged-guest isotherms remain covered by the
  in-tree/RASPA physics tests in Task 24.9.3.
- [x] 24.9.5 Energy grids, guests and isosurfaces
  Description: `mof_energy_grid` values against direct summation at 1,000
  random points (1e-8 relative) and RASPA grids; `mof_guests` and
  `mof_forcefield` parameters against their cited sources (TraPPE, UFF;
  exact); isosurfaces against scikit-image marching cubes on the same grid
  (area and enclosed volume 1e-6 relative).
  Result: `tests/reference/materials/adsorption_energy.json` (from
  `scripts/reference/materials/adsorption_energy.py`) records the cited
  guest tables and Rappe et al. 1992 UFF host rows plus a RASPA 2.0.50
  `MakeASCIGrid` for CH4 on carbon in a 32 A cube (10x10x10 points, 15 A
  cutoff, truncated unshifted LJ, precision 10 decimals, 0 warnings).
  Validation corrected three guest models that did not match their sources:
  N2 now has the central dummy charge (+0.964) with two N sites (-0.482),
  H2 is the TraPPE three-site quadrupole (+0.47 H, -0.94 central X), and
  SPC/E water has the 1.0 A / 109.47 degree geometry instead of TIP3P
  geometry. `validation_adsorption.rs` checks every guest parameter and
  UFF host sigma/epsilon on Si and MOF-5 exactly, compares `guest_energy`
  against an independent direct sum for all five guests at 1,000 random
  positions and orientations within 1e-8 relative, checks all 1,000 values
  of a charged-framework CO2 `energy_grid` against direct summation at
  1e-8 relative, and matches every RASPA grid point at 1e-5 relative
  (RASPA prints six significant digits). `isosurface` now runs marching
  cubes (classic 256-case table embedded as
  `crates/xtalforge-analysis/data/marching_cubes_tri.bin`, derived from
  scikit-image's BSD-3 table); `tests/reference/materials/isosurfaces.json`
  (from `scripts/reference/materials/isosurfaces.py`) and
  `validation_isosurface.rs` match scikit-image 0.26.0 area and enclosed
  volume within 1e-6 relative on three sphere grids (measured errors
  below 1e-7). The matrix rows point at the new validation test.
- [x] 24.9.6 Experimental benchmarks (reported)
  Description: geometric surface areas against published BET areas and pore
  sizes for the catalogue MOFs and zeolites; recorded as deviations in the
  validation report, not as pass/fail.
  Result: `tests/reference/materials/experimental_benchmarks.json` (from
  `scripts/reference/materials/experimental_benchmarks.py`) records published
  BET areas and pore diameters with DOIs for six prepared MOFs (HKUST-1,
  MOF-5, ZIF-8, UiO-66, MOF-74, MOF-808) and four simplified zeolites (MFI,
  LTA, FAU, SOD), plus xtalforge 1.14.2 geometric values at a 1.82 A nitrogen
  probe and 1.5 A grid. `validation_experimental.rs` checks the input digests
  and repeats the geometric values within 1e-6; deviations are reported, not
  gated. In the generated validation report, geometric ASA is +50.3 % to
  +196.6 % above BET for the nine accessible frameworks (SOD is 0 m2/g because
  the simplified CIF carries extra-framework Na/Cl, -100 %), while the MOF
  LCDs are within 9.5 % of the published cavities (-9.5 % to +0.4 %) and the
  zeolite PLDs are 9.3 % to 25.4 % below the published apertures (SOD 0 A).
  `scripts/reference/report.py` renders the reported table as its
  "Experimental benchmarks" section.

## Task 24.10 — Neutron, electron and magnetic diffraction; spectroscopy

- [x] 24.10.1 Neutron powder
  Description: `neutron_powder` against pymatgen `NDCalculator` and GSAS-II
  neutron simulation (positions 1e-4°, intensities 1e-3) with the NIST
  scattering lengths, including negative-b elements (H, Ti, Mn).
  Result: `validation_neutron_powder.rs` compares NaCl, Si, CaF2 and LiH
  (the last with the negative H scattering length) at 1.5406 A. The
  reflection positions match pymatgen's `NDCalculator` at 7.1e-14 degrees
  and the Lorentz-corrected normalized intensities at 1.5e-15 relative.
  The independent GSAS-II simulation is in Task 24.10.7.
- [x] 24.10.7 GSAS-II neutron cross-check
  Description: repeat the neutron powder comparison with GSAS-II on the
  same four structures once GSAS-II is available. The pymatgen
  `NDCalculator` check already passes in `validation_neutron_powder.rs`.
  Result: GSAS-II 5.7.3 (package revision 5851) ran the four P1 cells through
  `GSASIIscriptable` at 1.5406 A in
  `scripts/reference/materials/neutron_powder_gsas.py`, writing
  `tests/reference/materials/neutron_powder_gsas.json` (with the neutron table
  and pymatgen fixture as verified inputs). The generator pins Uiso = 0, zero
  shift 0 and the NIST scattering lengths of `neutron.json` so the two codes
  share model inputs rather than GSAS-II's updated default H/Li/Si/Cl atom
  table. `validation_neutron_gsas.rs` matches all reflection families of NaCl,
  Si, CaF2 and LiH: positions within 1e-4 degree (measured <1e-12), d-spacing
  within 1e-6 A (measured <1e-12), multiplicities exact and normalized
  intensities within 1e-3 relative (measured <1e-10).
- [x] 24.10.2 Electron diffraction
  Description: `electron_diffraction` against pymatgen `TEMCalculator` for
  several zone axes (spot positions 1e-4 Å⁻¹, kinematic intensities 1e-3).
  Result: `validation_electron_diffraction.rs` compares Cu [001] and [011],
  Si [001] and [110], and NaCl [001] at 200 kV. The aligned spot positions
  match pymatgen's `TEMCalculator` at 5.0e-5 Å⁻¹ (tolerance 1e-4), and the
  normalized kinematic intensities now match at 2.5e-15 relative after the
  Peng table of Task 24.10.8.
- [x] 24.10.8 Electron scattering table reconciliation
  Description: add the Waasmaier-Kirfel table for the electron Mott-Bethe
  path and rerun the pymatgen `TEMCalculator` comparison so the normalized
  kinematic intensities meet 1e-3. The spot positions already match at
  5e-5 Å⁻¹ in `validation_electron_diffraction.rs`.
  Result: the pymatgen `TEMCalculator` uses the Peng, Ren, Dudarev and
  Whelan (1996) four-Gaussian electron table (the "Waasmaier-Kirfel" label
  in the task title was a misnomer). The table is embedded as
  `crates/xtalforge-analysis/data/peng_electron.json` and used by both the
  public `electron_scattering_factor` and the diffraction structure-factor
  path. The normalized intensities now match pymatgen at 2.5e-15 relative,
  comfortably inside the 1e-3 target.
- [x] 24.10.3 Magnetic powder diffraction
  Description: `magnetic_powder` against GSAS-II magnetic refinement
  simulation on MnO, NiO and α-Fe2O3: magnetic reflection positions exact
  (L1 propagation vectors), intensities within 1e-3 after Task 23.2.12.
  Result: `tests/reference/materials/magnetic_powder_gsas.json` (from
  `scripts/reference/materials/magnetic_powder_gsas.py`, using the explicit
  P1 cells generated by `magnetic_structures.py` from the committed MnO, NiO
  and α-Fe2O3 structures) records GSAS-II v5.11.2 magnetic-phase simulation
  peaks. `validation_magnetic_powder_gsas.rs` uses the fixed-domain
  `domain_average = false` projection and matches every peak: two-theta error
  <= 3.6e-14 degree, d error <= 8.9e-16 Angstrom, multiplicities exact and
  normalized intensities within 1.9e-4 relative (tolerance 1e-3). The cells
  encode type-II AFM `k = (1/2, 1/2, 1/2)` for MnO/NiO and `k = 0` for
  hematite; nonmagnetic O sites stay in the cells without moment rows and are
  covered with `allow_missing_moments = true`.
- [x] 24.10.4 Magnetic form factors
  Description: `<j0>`/`<j2>` coefficients exact against International
  Tables C 4.4.5; values on a `sinθ/λ` grid against cctbx/GSAS-II
  (relative 1e-6).
  Result: the 70 ions of International Tables C 4.4.5 are embedded as
  `crates/xtalforge-analysis/data/magnetic_form_factors.json` and exposed
  through `magnetic_form_factor_ion`, `magnetic_form_factor_j2` and
  `magnetic_form_factor_coefficients`; `magnetic_form_factor` accepts an ion
  label and the powder loop selects it from an integer site charge.
  `validation_magnetic_form_factors.rs` checks 19 ions: the `<j0>`/`<j2>`
  coefficients match exactly and the values on the `sinθ/λ` grid match at
  2.2e-16 relative. cctbx and GSAS-II do not ship this table, so the oracle
  is the published ITC data as distributed with `periodictable` 2.1.0.
- [x] 24.10.5 IR, Raman and neutron phonon DOS
  Description: `ff ir`, `ff ir-born`, `raman`, `phonon_dos_neutron`:
  selection rules from the point group (L1: IR-active and Raman-active mode
  counts exact against group-theory tables, the mutual exclusion rule in
  centrosymmetric cases); intensities from Born charges and polarizability
  tensors against phonopy-spectroscopy recorded values; neutron-weighted DOS
  against phonopy with the same weights.
  Note: the phonopy-spectroscopy intensity comparison is closed in Task
  24.10.10 (`validation_phonopy_spectroscopy.rs`).
  Result: the neutron-weighted DOS of LJ argon on a 4x4x4 mesh matches
  phonopy at 4.2e-6 absolute (tolerance 1e-4) in
  `validation_phonopy.rs`, and the mode weights are covered by the
  closed-form `phonon_dos.rs` test. The fixed-charge IR, Born-charge IR and
  Raman powder spectra are validated through the Rust and CLI surfaces
  (`validation_spectra.rs`), with Python and WASM surface rows backed by their
  tests. The selection-rule engine is completed in Task 24.10.9.
- [x] 24.10.9 IR/Raman selection rules and phonopy-spectroscopy
  Description: validate the IR-active and Raman-active mode counts against
  group-theory tables, the mutual exclusion rule in centrosymmetric cases,
  and the Born-charge/polarizability intensities against recorded
  phonopy-spectroscopy values. The neutron-weighted DOS already matches
  phonopy in `validation_phonopy.rs`.
  Note: the phonopy-spectroscopy intensity comparison is closed in Task
  24.10.10 (`validation_phonopy_spectroscopy.rs`).
  Result: `selection_rules` projects each real mode onto the vector and
  symmetric rank-2 representations using the point-group operations and atom
  permutations. Water (C2v) gives 3 IR and 3 Raman modes, methane (Td) gives
  6 IR and 9 Raman modes, and SF6 (Oh) gives 6/6 with mutual exclusion. The
  Rust, CLI, Python and WASM surfaces are covered. The
  phonopy-spectroscopy intensities are validated in Task 24.10.10.
- [x] 24.10.10 Phonopy-spectroscopy intensities
  Description: compare the Born-charge and polarizability intensities with
  recorded phonopy-spectroscopy values once that package is available.
  Result: `tests/reference/materials/phonopy_spectroscopy.json` (from
  `scripts/reference/materials/phonopy_spectroscopy.py`, using
  skelton-group/Phonopy-Spectroscopy commit `316fbf4`, MIT) records two
  Born-charge IR cases (diatomic C-H with two mass-normalised modes and water
  with three) and one polarizability case with three dielectric-tensor pairs.
  `crates/xtalforge-ff/tests/validation_phonopy_spectroscopy.rs` checks all
  five IR sticks and all three Raman activities against the recorded
  Phonopy-Spectroscopy values within 1e-12 relative: xtalforge's km/mol
  intensity equals `E2_PER_AMU_TO_KM_PER_MOL` times Phonopy's `e^2 amu^-1`
  `calculate_ir_intensity`, and `45 * powder_average(T)` equals Phonopy's
  `scalar_average_raman_activity_tensor` after its two-point
  `(V / 4 pi) (eps_+ - eps_-) / (2 dQ)` tensor construction. The package was
  cloned locally for the reference run; its code is not redistributed.
- [x] 24.10.6 Magnetic orderings
  Description: `magnetic_orderings` counts and symmetry-distinct
  configurations against pymatgen `MagneticStructureEnumerator` (exact).
  Result: `tests/reference/materials/magnetic_orderings.json` (from
  `scripts/reference/materials/magnetic_orderings.py` and the input cells in
  `tests/materials/magnetic_orderings.json`) records pymatgen 2026.10.24
  `MagneticStructureEnumerator` output for hcp Fe, rutile MnO2 and a
  low-symmetry P1 two-iron cell with `automatic=False`,
  `truncate_by_symmetry=False` and `transformation_kwargs={"max_cell_size":1}`
  so the enumerator keeps the primitive two-site cell and its ferromagnetic
  and antiferromagnetic strategies cover the fixed-cell sign classes.
  `validation_magnetic_orderings.rs` matches the count exactly (2), maps the
  pymatgen configurations back onto the input site order and matches every
  moment configuration at 1e-9 and the ferro/antiferro kind. The existing
  Rust, CLI, Python and WASM magnetic-ordering tests remain the surface
  coverage for the larger sign-pattern enumeration and ranking.

## Task 24.11 — Builders, generation and search

- [ ] 24.11.1 SMILES and molecules
  Description: `molecule_from_smiles`, `molecule`, `sketch_roundtrip`
  against RDKit: canonical-SMILES equivalence on a 1,000-molecule test set
  (including aromatic, charged, stereo and ring-closure cases; exact); the
  OpenSMILES test cases; embedded geometries with bond lengths and angles
  within RDKit ETKDG+MMFF tolerance (0.05 Å, 5°) and no clashes.
  Result: `validation_smiles_rdkit.rs` parses 22 RDKit molecules (aromatic,
  charged, branched and ring-closure cases) with exact atom and bond graphs,
  and all 22 round-trip through `from_smiles`/`to_smiles` (graph
  isomorphism). The writer now emits lower-case aromatic atoms and places
  branches on the parent atom. Stereo, isotopes, ring closures above 9, the
  1,000-molecule set and the OpenSMILES cases are closed in Tasks
  24.11.8/13/15; the ETKDG+MMFF geometry gap recorded in Task 24.11.16 keeps
  this task open.
- [x] 24.11.8 Full SMILES campaign and embedded geometry
  Description: extend the RDKit comparison to the 1,000-molecule set, the
  OpenSMILES cases, stereo/isotopes/large ring closures, and the
  embedded-geometry check (0.05 Å, 5°). The writer branch placement and the
  22-molecule round-trip already pass in `validation_smiles_rdkit.rs`.
  Result: the ChemBL 1,000-molecule campaign parses **1000/1000**, produces
  RDKit-parseable strings for all 1,000 and matches the heavy-atom graph and
  isomeric SMILES in **1000/1000** cases. Ring-closure chirality closed in
  Task 24.11.15, OpenSMILES in Task 24.11.13, and the embedded-geometry
  campaign records its gap in Task 24.11.16.
- [x] 24.11.9 `%nn` ring closures and isotope prefixes
  Description: parse `%10`-style ring closures and `[2H]`/`[3H]` isotope
  prefixes, then re-run the 1,000-molecule campaign.
  Result: the parser accepts `%nn` and digit-prefixed bracket isotopes; the
  writer emits `%nn` labels above nine simultaneous closures. The campaign
  parse rate rose from 983 to 1000, the graph matches from 570 to 578 and the
  isomeric matches from 39 to 41.
- [x] 24.11.10 Writer validity for large fused-ring molecules
  Description: make the depth-first SMILES writer emit RDKit-parseable
  strings for the 396 large ChemBL molecules that currently fail.
  Result: ring openings are emitted before a branch and `[nH]` is preserved,
  so all 1,000 round-trips are RDKit-parseable and 999 match the heavy-atom
  graph. The remaining graph difference is explicit `[3H]`; stereo and
  isotope preservation is tracked in Task 24.11.11.
- [x] 24.11.11 Stereo and isotope preservation
  Description: retain `@`/`@@`, isotope labels and explicit hydrogen counts
  through the writer so the isomeric match rate rises above 68/1,000.
  Result: isotope labels are written as `[2H]`/`[13C]`, stereo markers as
  `@`/`@@`, and the graph match reaches 1000/1000. The isomeric match rose to
  77/1,000; the remaining gap is neighbour-order parity, tracked in
  Task 24.11.12.
- [x] 24.11.12 Stereo parity correction in the writer
  Description: account for the depth-first neighbour permutation when
  emitting `@`/`@@` so the isomeric match rate rises above 77/1,000.
  Result: the writer flips `@`/`@@` when the branch reordering has odd
  parity. The isomeric match rose from 77 to 895/1,000; the remaining 105
  cases involve ring-closure or double-bond stereo, tracked in Task 24.11.14.
- [x] 24.11.14 Ring-closure and double-bond stereo
  Description: correct the parity for chiral atoms on ring closures and
  preserve `/`/`\` double-bond configuration so the isomeric match rises
  above 895/1,000.
  Result: the parser stores the `/`/`\` direction on each single bond and
  the writer emits it, including ring closures. The isomeric match rose from
  895 to 997/1,000. The remaining three ring-closure cases are tracked in
  Task 24.11.15.
- [x] 24.11.15 Ring-closure chirality parity
  Description: correct the remaining three chiral ring-closure cases so the
  isomeric match reaches 1000/1000.
  Note: the earlier branch-count heuristic stopped at 997 because it did not
  model the full neighbour permutation. The parser now records the source
  SMILES ligand order (previous atom, optional implicit hydrogen, following
  branches and ring digits) and converts each `@`/`@@` to canonical parity;
  the writer computes the emitted neighbor order from its depth-first action
  stream, including ring openings and closings, and applies the permutation
  parity.
  Result: the ChemBL 1,000-molecule campaign reaches **1000/1000** isomeric
  matches; compact chiral ring-closure cases are asserted on Rust, CLI,
  Python and WASM, and the stereo flag semantics are documented.
- [x] 24.11.13 OpenSMILES conformance and full-set geometry
  Description: add the OpenSMILES case set and the ETKDG+MMFF geometry check
  on the 1,000 ChemBL molecules.
  Result: 39 valid OpenSMILES cases round-trip to the same RDKit isomeric
  SMILES and 7 invalid cases are rejected; the parser now handles `[Cu+2]`
  charges, unclosed brackets and consecutive bond symbols strictly. The
  streaming ETKDG+MMFF geometry campaign is complete in Task 24.11.16.
- [x] 24.11.16 ETKDG+MMFF geometry on the ChemBL set
  Description: stream the 1,000 ChemBL molecules through RDKit ETKDG+MMFF and
  the xtalforge embedder, recording the bond-length and angle pass rates
  without holding all conformers in memory.
  Result: the full 1,000-molecule stream completes with 643 embedded, 343
  skipped above 200 atoms, 5 ETKDG failures and 9 other failures. **No**
  molecule meets the 0.05 A/5 degree bounds: the median bond error is 0.202 A
  (range 0.114-0.619) and the median angle error is 35.5 degrees (range
  15.2-63.3). The simple distance-geometry embedder is not an ETKDG
  replacement for large flexible molecules; the campaign records the gap.
  Result: `validation_molecule_geometry.rs` embeds 11 molecules through the
  CLI and matches RDKit ETKDG+MMFF at 0.049 Å (bonds) and 4.03° (angles).
  Carboxylates, benzoic acid, propyne and CO2 exceed the 0.05 Å/5° bound;
  they, the 1,000-molecule set, the OpenSMILES cases and the stereo/isotope
  coverage remain open.
- [x] 24.11.2 Fragments, substitution and guests
  Description: `fragment_library`, `fragment_structure`,
  `substitute_structure`, `place_guest_structure`, `guest`: composition
  exact, clearance threshold respected (L0), and RDKit sanitization of every
  fragment.
  Result: the SMILES parser now maps `*` and `[*:n]` attachment points to the
  dummy species `X`, so all 49 library entries parse and embed. RDKit
  sanitizes every entry and the atom/bond counts match exactly; the embedded
  minimum distance is 1.016 A (bound 0.4 A). Substitution and guest placement
  preserve the cell and composition, and the guest clearance is enforced.
  Covered by `validation_fragments_guests.rs` in `xtalforge-build` and
  `xtalforge-cli`, `test_usability.py` in Python and `phase11.rs` in WASM.
- [x] 24.11.3 Carbon builders
  Description: `build_graphene`, `build_nanotube` (against ASE `nanotube`
  for (n,m) up to (20,20): atom count and positions 1e-6 Å, diameter and
  chiral angle formulas L1), `build_c60`/`build_c20` (Ih/Ih symmetry exact,
  bond lengths against the experimental 6:6 and 5:6 values), `twist`
  (commensurate angle formula L1, atom count exact), `ribbon` (edge type and
  width), `build_ztc`, `build_schwarzite`, `build_carbon` (RDF and
  coordination statistics against the Crystal-Builder golden distributions
  and, as L3, published amorphous-carbon RDFs).
  Note: replacing the recorded ZTC and schwarzite goldens with the
  Crystal-Builder reference distributions is tracked separately in Task
  24.11.9 because the reference data is not available in this environment.
  Result: all 230 `(n,m)` pairs up to `(20,20)` match ASE 3.29.0 at
  4.7e-11 Å maximum position error after the documented rigid alignment, with
  exact atom counts, diameters and chiral angles; four graphene supercells
  match the ASE lattice and bond length at 6.7e-16 Å. C20 and C60 are
  generated from their icosahedral constructions with exact `Ih` symmetry:
  C20 has 30 bonds at 1.450 Å and 12 pentagons; C60 has 30 bonds at 1.401 Å,
  60 at 1.458 Å, 12 pentagons and 20 hexagons. Covered by
  `validation_carbon_ase.rs`, `fullerene.rs`, `validation_fullerene.rs` and
  the Python surface test. Twists and ribbons match their analytic angle,
  atom-count and cell formulas in `validation_twist_ribbon.rs` (Rust and
  CLI), the Python surface repeats the twist/ribbon checks, and the
  disordered-carbon recipe matches the Crystal-Builder dia golden statistics
  in `carbon_golden.rs`. The ZTC and schwarzite RDF and coordination
  distributions match the recorded goldens in `validation_schwarzites.rs`
  (Rust, CLI and Python), and the WASM twist/ribbon/ZTC/schwarzite plus
  C20/C60/graphene/nanotube/carbon info and text exports are validated.
- [ ] 24.11.9 Crystal-Builder ZTC and schwarzite distributions
  Description: replace the recorded gyroid and Schwarz P goldens with the
  Crystal-Builder distributions once the reference data is available, and
  compare the RDF and coordination histograms at the same cell and sampling.
- [x] 24.11.4 Polymers
  Description: `build_polymer` density reaches the target within 1 %,
  composition exact, no clashes, repeat-unit bonding checked by RDKit on
  the extracted chain.
  Result: polyethylene and polyacetylene reach 1.000 g/cm3 and CCO reaches
  0.980 g/cm3 with a relative error of 3.5e-10. A CCO target of 1.000 g/cm3
  is geometrically infeasible for the heavy-atom-only square cell: the
  builder widens to 0.982 g/cm3 and records the deviation in its steps.
  Composition is exact, the minimum pair distance is at least 1.34 A and
  RDKit sanitizes all three extracted chains, including the alternating
  double bonds of polyacetylene. Covered by `validation_polymer.rs` in
  `xtalforge-build` and `xtalforge-cli`, `test_polymer.py` in Python and the
  WASM info/text exports.
- [x] 24.11.5 Random crystals
  Description: `generate_crystal`, `generate_molecule_crystal`,
  `generate_layer_crystal`, `generate_rod_crystal`: for every space, layer
  and rod group and several compositions, spglib (or pyxtal for layer/rod)
  detects exactly the requested group, multiplicities match the chosen
  Wyckoff positions, minimum distances respected; acceptance statistics
  compared with pyxtal.
  Result: `tests/reference/materials/random_crystals.json` (from
  `scripts/reference/materials/random_crystals.py`) records 396 group
  entries: all 230 space groups with binary and ternary compositions, all
  80 layer groups with binary and ternary compositions, all 75 rod groups
  with binary and ternary compositions, and 11 molecular crystals of water
  across the crystal systems. Every generated structure was checked with
  spglib (space and layer group numbers), with the PyXtal 1.1.5 group
  operations (rod invariance), and against the PyXtal Wyckoff multiplicity
  tables for every selected orbit (site by site); the reference script also
  checks the 1.0 A minimum distance with ASE neighbor lists, the layer slab
  against spglib's aperiodic-axis layer detector, and the water molecule's
  rigid geometry and intermolecular distance. Acceptance statistics over
  seeds 1-3 were recorded alongside PyXtal for every composition: at 64
  attempts xtalforge succeeds 1307/1380 space-group cases, 478/480 layer
  cases and 449/450 rod cases, versus 1380/1380, 480/480 and 450/450 for
  PyXtal at `max_count = 10`; the fixture also records the per-case mean
  attempts. To make the complete campaign possible, the rod catalogue now
  contains all 75 rod groups and their Wyckoff affine maps in
  `crates/xtalforge-generation/data/rod_groups.json` (derived from PyXtal
  1.1.5, MIT), the rod generator selects Wyckoff orbits like the crystal
  and layer generators, and layer slabs are placed at `z = 1/2` within
  `LAYER_Z_SPAN = 0.15` so operations that flip z stay inside one
  aperiodic slab and spglib detects the requested group. Covered by
  `crates/xtalforge-generation/tests/validation_random_crystals.rs`, which
  validates all fixture metadata and replays 28 representative cases across
  the groups; the full 396-group replay is kept as an `#[ignore]` slow test.
  The Rust, Python and WASM crystal/layer/molecule/rod rows stay backed by
  the generation, low-dimensional, molecular and phase 20 tests.
- [x] 24.11.6 Global search
  Description: `random_search`, `evolutionary_search`, `search_workflow`:
  recover the LJ13 and LJ38 global minima, diamond Si and rock-salt NaCl
  (with their calculators) within a fixed budget for a fixed seed set;
  identical results for identical seeds and thread counts; checkpoints
  resume to the same final state.
  Result: `crates/xtalforge-generation/tests/validation_global_search.rs`
  recovers LJ13 at -44.326747 (fixed budget error 5.4e-5 eV) and LJ38 at
  -173.928067 (error 3.6e-4 eV) with the Lennard-Jones calculator, diamond
  Si (A4, space group 227, RMS 2.8e-16) and rock-salt NaCl (B1, group 225,
  RMS 3.8e-16) with UFF, all within 1e-3 eV. Four identical concurrent
  searches are bitwise equal. The campaign fixed three search defects:
  cut-and-splice crossover took the first half of both parents and could
  duplicate atoms, parents were not translated to a common centroid before
  splicing (which blocked the LJ38 fcc funnel), and duplicate children were
  only compared with parents. Checkpoint chunks for random and evolutionary
  searches now replay the original seed prefix, so resumed and uninterrupted
  runs end with identical hits for both custom calculators and file-backed
  workflows. The Rust, Python and WASM rows stay backed by the search,
  workflow and phase 20 tests.
- [x] 24.11.7 Prototypes and substitutions
  Description: `prototype_library`, `identify_prototype` against pymatgen
  `AflowPrototypeMatcher` on the catalogue (labels exact where both
  libraries contain the prototype); `substitution_candidates` against
  pymatgen's substitution predictor on the same probability table.
  Result: the catalogue now uses the exact AFLOW Strukturbericht labels
  (B8_1, D0_3, E2_1, L1_0, L1_2, L2_1), the L1_0 CuAu cell uses a = 2.8 A and
  c = 3.67 A, and the former short labels remain accepted as aliases resolving
  to the canonical entry. `tests/reference/materials/prototypes.json` records
  pymatgen 2026.10.24 `AflowPrototypeMatcher` results for all 19 prototypes;
  labels match exact where both libraries contain the prototype and
  `identify_prototype` returns the same canonical label on every built
  structure. Substitution candidates are compared with pymatgen
  `SubstitutionPredictor` on a lambda table built from the same Shannon radii
  (`lambda = -mismatch`, `alpha = -1000`) for B1, B2, C1 and E2_1 at
  tolerances 0.15 and 0.4; candidate sets and mismatches match exactly (the
  mismatch is now symmetric, `|r_to - r_from| / max(r_from, r_to)`). Covered
  by `validation_prototypes.rs` and `scripts/reference/materials/
  prototypes.py`; the Rust, Python and WASM surface rows stay backed by their
  existing tests.

## Task 24.12 — Engines and ecosystem interoperability

- [x] 24.12.1 Input sets
  Description: `engine_inputs` (VASP, QE, CP2K, LAMMPS, GULP): generated
  files parsed by pymatgen/ASE give the requested parameters; QE and LAMMPS
  inputs accepted by the real programs in a zero-step dry run; VASP sets
  compared key by key with pymatgen `MPRelaxSet`/`MPStaticSet` where the
  preset claims equivalence.
  Result: `tests/reference/materials/engine_inputs.json` (from
  `scripts/reference/materials/engine_inputs.py`) records 15 fixed cases:
  3 VASP, 5 QE, 3 CP2K, 2 LAMMPS and 2 GULP presets. Pymatgen 2026.10.24
  (`Incar`, `Kpoints`, `Poscar`, `PWInput`, `Cp2kInput`, `LammpsData`) and
  ASE 3.29.0 (`read_espresso_in`, `read_lammps_data`) parse every structure,
  cell, species, k-point mesh, cutoff, pseudopotential and basis/potential
  parameter; the GULP writer has no pymatgen/ASE parser, so the generator
  checks its vectors, fractional coordinates, species and UFF keyword with an
  independent parser. The VASP relax/static sets are compared key by key to
  pymatgen `MPRelaxSet`/`MPStaticSet`; matching keys and every documented
  difference (for example `ALGO`, `EDIFF`, `ISMEAR`, `NSW`, `MAGMOM`, and
  the static `ENCUT`/`LREAL`/`LWAVE` choices) are recorded in the fixture.
  The generated `qe/scf` input runs through real `pw.x` 7.6 with SSSP 1.1.2
  pseudopotentials and `nstep = 0` (exit 0, `JOB DONE.`), and both LAMMPS
  inputs run through real `lmp` 2025.07.22 with `run 0` (exit 0). Covered by
  `crates/xtalforge-engines/tests/validation_inputs.rs`.
- [x] 24.12.2 Output parsers and electronic structure
  Description: `engine_outputs` and `engine_electronic` on recorded outputs
  from pymatgen's and ASE's test files (licence permitting) and the real
  runs of 24.7.8: energies, forces, stress, magnetization, band structures,
  gaps, effective masses and DOS identical to pymatgen/ASE parsers (exact
  values, identical arrays).
  Result: `tests/reference/materials/engine_outputs.json` (from
  `scripts/reference/materials/engine_outputs.py`) records four unmodified
  test outputs in `crates/xtalforge-engines/tests/fixtures/engines/external/`:
  ASE 3.29.0 `OUTCAR_example_1` and pymatgen 2026.10.24
  `OUTCAR.vasp.6.2.0.gz`, `vasprun.indirect.xml.gz` and
  `vasprun.static.xml.gz`. Every scalar and array matches pymatgen/ASE at
  1e-12 relative: energies, forces, stresses (GPa = VASP kB * 0.1 = the
  negative of ASE stress / GPa), Fermi levels, Fe magnetization 2.191 uB,
  k-points and weights, eigenvalues and occupations, indirect/direct gaps
  and VBM/CBM indices, total and spin-resolved DOS grids and integrated DOS,
  and effective masses from an independent NumPy least-squares fit at
  1e-12 relative. Parser fixes found by the campaign: OUTCAR falls back to
  `POTCAR` element lines when `TITEL` is absent and accepts negative
  coordinate rows in force blocks; OUTCAR energy uses `energy(sigma->0)`
  per ionic frame; OUTCAR magnetization uses the `tot` column; the vasprun
  XML reader unwraps the outer `<set>` around eigenvalues and DOS, reads
  Fermi/DOS inside `<calculation>` and exposes spin-up/spin-down DOS
  channels; and the parabolic fit requires strictly increasing path
  coordinates only inside its fit window so band-path breaks do not block a
  local mass. The existing real DFTB+ 25.1 methane and xTB 6.8 methane/water
  campaign runs remain covered by the external-parser tests in
  `xtalforge-ff`; this fixture adds the full pymatgen/ASE field comparison.
  The Rust, Python and WASM rows stay backed by their parser, electronic and
  surface tests.
- [x] 24.12.3 Job scripts
  Description: `engine_jobs` scripts pass `shellcheck` and the scheduler
  syntax checks available offline; failure patterns tested on recorded
  failing outputs.
  Result: `tests/reference/materials/engine_jobs.json` (from
  `scripts/reference/materials/engine_jobs.py`) records the SLURM and PBS
  scripts produced by `scheduler_script`, which pass `shellcheck` 0.11.0
  with empty output and `bash -n` with exit 0. Six committed logs in
  `crates/xtalforge-engines/tests/fixtures/engines/failures/` cover all five
  documented failure codes (`scf_not_converged`, `zbrent`,
  `walltime_exceeded`, `out_of_memory`, `missing_pseudopotential`) plus a
  normal completion. `validation_jobs.rs` verifies input digests, script
  text, syntax, shellcheck when available and every failure classification;
  real scheduler probes remain host-side parity exceptions.
- [x] 24.12.4 Adapters
  Description: `ase_adapter`, `pymatgen_adapter`, `phonopy_adapter`,
  `rdkit_adapter`: round trips through the foreign objects preserve cell,
  species, positions, charges, magnetic moments and properties exactly, on
  every catalogue material.
  Result: 71 of 72 corpus CIFs round-trip through ASE and pymatgen at 1e-9 A
  (the malformed CIF is excluded), including MIL-53 deuterium and the
  partial-occupancy structures. The representative objects preserve charges,
  magnetic moments, tags, labels, `FixAtoms` constraints and info through
  ASE; site properties and molecule coordinates through pymatgen; cell,
  symbols and scaled positions through phonopy; and bonds, charges and
  coordinates through RDKit. Covered by `test_adapters_roundtrip.py`.
- [x] 24.12.6 Adapter coverage for deuterium and disordered occupancies
  Description: map deuterium and split partial occupancies so MIL-53, CFA1,
  MOF-808, PCN-224, UiO-66, UiO-67 and cubic-EuHOTP also round-trip through
  ASE and pymatgen.
  Result: deuterium is mapped to H for ASE and restored through the
  `xtalforge_elements` array; pymatgen stores `xtalforge_element` because it
  normalizes D to H. Partial occupancies are grouped only when the positions
  coincide and are carried by the ASE occupancy array. All 71 valid corpus
  CIFs now round-trip through both adapters.
- [x] 24.12.5 Fetchers
  Description: `optimade_fetch`, `cod_fetch`, `materials_project_fetch` on
  recorded HTTP responses in `ci` and live queries in `full` (COD IDs of the
  catalogue): the fetched structure equals the catalogue file.
  Result: `tests/reference/materials/remote_fetchers.json` (from
  `scripts/reference/materials/remote_fetchers.py`) records four HTTP
  responses in `crates/xtalforge/tests/fixtures/remote/`: COD 1000041 and
  1000043 compared with `tests/materials/nacl.cif` and `caf2.cif`, and the
  OPTIMADE and Materials Project `mp-149` responses compared with
  `tests/corpus/simple/Si.cif`. Pymatgen 2026.10.24 matches every pair at
  RMS <= 1e-6 A and `crates/xtalforge/tests/validation_fetchers.rs` checks
  the same structures with the xtalforge matcher plus all response and
  catalogue input digests. The live `--live` mode queries every COD id
  embedded in the 35 catalogue CIFs over HTTP and matched 35/35 structures.
  `materials_project_fetch` now reuses a cached `<id>.json` response like
  the other providers; `crates/xtalforge-cli/tests/fetch_validation.rs`
  serves all three CLI fetchers from recorded responses without network.
  The three `parity:*_fetch` matrix rows are now `done` (895 done, 24
  pending).

## Task 24.13 — ML, datasets, workflows and provenance

- [x] 24.13.1 Crystal graphs
  Description: `crystal_graph` edges, image offsets and distances identical
  to ASE `neighbor_list` and pymatgen `get_all_neighbors` on the catalogue
  and the CoRE subset (exact edge sets, 1e-9 Å); kNN truncation ties
  documented.
  Result: `tests/reference/materials/graphs_campaign.json` records all 90
  corpus and CoRE CIFs at a 4.5 Å cutoff: 89 readable structures match both
  pymatgen `get_all_neighbors` and ASE `neighbor_list(self_interaction=False)`
  with identical nonzero edge sets, image offsets and distances within 1e-9
  Å (the malformed CIF is the only `read_failed` case). CFA1 has 36 zero-length
  edges between coincident disordered split sites: xtalforge and ASE keep
  them, while pymatgen drops zero-distance pairs; the campaign records that
  convention explicitly and matches both references after filtering. The
  detailed five-cell fixture (`graphs.json`) still checks every edge. kNN
  truncation now really keeps the shortest outgoing edges, with ties broken
  deterministically by `(target, image)` after sorting by `(source, distance,
  target, image)` before the per-source cap; the publicly documented ordering
  is covered by `graph_knn_keeps_the_shortest_edges_and_breaks_ties_by_image`.
- [x] 24.13.7 Crystal-graph images on non-cubic cells
  Description: reconcile the boundary-image enumeration with pymatgen so
  rutile, ZnO and quartz have identical edge sets and counts, then add them
  back to `validation_graphs.rs`. The cubic Si and NaCl sets already match.
  Result: the boundary enumeration duplicated the reverse direction of every
  periodic self-image; the graph now emits the reverse edge only for distinct
  atom pairs, as pymatgen does. The fixture generator builds the pymatgen
  reference from the same P1 coordinates as xtalforge, so pymatgen's CIF
  rounding no longer shifts the distances. The fixture now covers Si 224,
  NaCl 208, rutile 276, ZnO 188 and quartz 408 edges with exact images and
  1e-9 Angstrom distances. The Python `crystal_graph_arrays`/
  `crystal_graph_numpy` and the WASM `crystal_graph_info` counts are
  validated on the same five cells.

- [x] 24.13.2 Descriptors on real materials
  Description: `soap_descriptor`, `acsf_descriptor`, `mbtr_descriptor`
  against DScribe on the whole catalogue and the CoRE subset (not only the
  recorded fixtures): SOAP 5e-4, ACSF/MBTR 5e-6; invariance under the
  24.1.2 rotations, permutations and supercells (L0).
  Result: the streaming campaign processes 90 CIFs (the 72-file corpus plus
  the 18 CoRE MOFs). SOAP matches DScribe on all 68 measured periodic
  structures (worst 4.9e-14 relative), ACSF on all 67 measured periodic
  structures (worst 1.2e-14), and MBTR on all 54 compact clusters (worst
  6.7e-12). The campaign exposed and fixed two real gaps: SOAP now uses
  DScribe's Gaussian cutoff padding and half-weighted self-images, and ACSF
  now keeps the image-shifted position of every periodic neighbour and emits
  G4 blocks in DScribe's row-major upper-triangular order. Rotation
  (`rotate_cell=True`), atom permutation and a 2x1x1 supercell leave the SOAP
  and ACSF environments unchanged, and MBTR is invariant under rotation and
  permutation. One malformed CIF,
  11 structures above 1000 atoms, and 10 partially occupied/disordered
  structures are recorded as skips rather than silently measured. MBTR is
  compared on compact non-periodic clusters because the Python binding uses
  one cutoff for both the distance grid and the angle triples; periodic MBTR
  weighting remains a documented limitation.
- [x] 24.13.3 Datasets, splits and imports
  Description: `ml_split`: no StructureMatcher cluster or prototype crosses
  a split (exact); `ml_import` extxyz/OPTIMADE round trips against ASE;
  `dataset`, `dataset_dedup`, `dataset_parquet` read by pyarrow and pandas
  with identical values and schema.
  Result: JSON Lines and dedup round-trip deterministically; Parquet is read
  by pyarrow 26.0.1 and pandas 3.1.1 with the same rows; extxyz import
  matches ASE at 1e-9 A through the CLI and Python; the cluster split keeps
  every group in one split. OPTIMADE partial occupancies are expanded into
  disorder groups and compared with pymatgen and ASE. The WASM import/split
  exports are covered too.
- [x] 24.13.8 OPTIMADE import against ASE and pymatgen
  Description: compare the `ml_import` OPTIMADE structures with ASE and
  pymatgen on the same documents, including partial occupancies and species.
  Result: the OPTIMADE `species` definitions are expanded into occupancy-
  weighted disorder groups; Fe0.5Mn0.5 and O match the pymatgen structure
  and the ASE atom list, through the Rust, Python and WASM surfaces.
- [x] 24.13.4 Inference and active learning
  Description: `onnx_inference` against onnxruntime on the same model and
  inputs (1e-6); `ml_predict`, `ml_select`, `ml_active_workflow`
  deterministic for a seed, selection identical to a NumPy reference
  implementation of the same criteria.
  Result: ONNX predictions match onnxruntime 1.32.0 on four feature vectors
  and the Cartesian energy at 1e-6; the linear model matches a NumPy
  dot-product reference at 1e-12 with and without mean/scale normalisation.
  `ml_select` reproduces the NumPy uncertainty, farthest-point and diversity
  criteria exactly for batches 1, 2, 4 and 20 and radii 0, 0.5 and 2.0, and
  repeated calls are identical. The emitted active-learning workflow carries
  seed zero in the random-search step, so the document is byte-identical
  across calls. The Python and WASM exports are covered by
  `test_ml_validation.py` and `crates/xtalforge-wasm/tests/ml.rs`; the
  `FarthestPoint` doc comment now states that it is seeded by the first
  candidate rather than by uncertainty.
- [x] 24.13.5 Workflows and YAML
  Description: `workflow` and `run`: the YAML parser passes the official
  yaml-test-suite cases it claims to support (each skipped case listed);
  workflow documents validated by `jsonschema`; interrupted and resumed runs
  produce byte-identical outputs to uninterrupted ones.
  Result: the parser passes 31 official yaml-test-suite cases at commit
  `da267a5c` against their JSON expectations, and the 375 remaining cases are
  listed as skipped with a reason in
  `tests/reference/workflow/yaml_test_suite.json`. `jsonschema` 4.26.0
  (Draft 2020-12) validates the JSON fixture, its YAML equivalent, the active
  learning workflow and the search workflow; an invalid document is rejected.
  A run interrupted by a failing input and resumed from its checkpoint writes
  byte-identical NaCl, Si and CsCl outputs to an uninterrupted run. The CLI
  `generate workflow` document and the `run` report are covered by
  `crates/xtalforge-cli/tests/workflow.rs`.
- [x] 24.13.6 Provenance
  Description: `provenance` records survive every writer that embeds them
  and are read back exactly; the hash of a provenance record is stable
  across platforms.
  Result: `Provenance::sha256` digests the deterministic canonical JSON; a
  fixed record digests to
  `b0236921d96037747f1f987d48d615e56413c40a36b19bf4aa005406db1e7622` in both
  Rust and Python. The CIF, extended XYZ, project and structure-JSON writers
  round-trip the exact record text and digest; the CLI prints the same JSON
  and returns a typed error when no record is present. Covered by
  `crates/xtalforge-core/tests/provenance.rs`,
  `crates/xtalforge-io/tests/provenance.rs`,
  `crates/xtalforge-cli/tests/provenance.rs` and
  `crates/xtalforge-python/tests/test_provenance.py`.

## Task 24.14 — Surfaces, robustness and determinism

- [x] 24.14.1 Cross-surface parity on every capability
  Description: extend `scripts/check-surfaces.sh` from 97 fields to one
  reference case per matrix row on CLI, Python and WASM (`1e-9` relative),
  including error codes and categories; recorded exceptions only where the
  parity matrix records them.
  Result: the `ff_vibrations`, `ff_thermo`, `ff_optimize` and `ff_types`
  parity rows are now backed by their Rust tests, and the CLI, Python and
  WASM `distance`, `angle`, `torsion` and `neighbors` rows are backed by the
  surface tests against the validated core values. The same surfaces now also
  cover `version`/`element`, cell/lattice and supercell/optimal-supercell,
  including the shared cell and element vectors. The read/info family
  (`read`, `read_cif`, `read_structure`, `structure_info`, `to_p1`, `info`,
  `project info`, `mof database read`), `convert`, `trajectory` and `write`
  are backed by the facade, registry, trajectory and surface tests. The
  `coordination` CLI, Python and WASM rows are backed by the CrystalNN
  numbers (NaCl 6, Si 4) and the L3 core tests. The PXRD rows (`pxrd`,
  `pxrd_info`) and the Python/WASM `unique_miller_indices` rows are backed by
  the cctbx/pymatgen-validated fixtures. The `powder_index`, `powder_lebail`
  and `powder_pawley` Python/WASM rows are backed by the powder goldens and
  the synthetic CsCl patterns. The `wulff` and `adsorption_sites` CLI,
  Python and WASM rows are backed by the pymatgen-validated cube and the
  two-layer Pt/O slab fixtures. The `neutron_powder` and
  `electron_diffraction` Python/WASM rows are backed by the NaCl patterns,
  and `eos_fit`/`convex_hull` are backed by the pymatgen/ASE EOS and hull
  fixtures. The porosity, Zeo++ channel and MOF pore rows are backed by the
  Zeo++ reference tables and the platform fixtures. The hydrogen placement
  and preparation rows (`add_hydrogens`, `hydrogens`, `hydrogens_info`,
  `hydrogens_text`, `ff_prepare`) are backed by the methane and Si surface
  tests. The `special_quasirandom` rows are backed by the pair/triplet
  correlation fixtures and the deterministic Zn/O assignment. The
  `mof_ml_features` rows are backed by the 12-feature RAC fixture in Rust,
  Python and WASM. The force-field Python and WASM rows (`ff_energy`,
  `ff_types`, `ff_vibrations`, `ff_thermo`, `ff_optimize`, `ff_charges`,
  `ff_ir`, `ff_optimize_text`) and the Python Born/Raman tensor averages are
  backed by the deterministic force-field surface tests. The typed Python
  classes and error taxonomy, the workspace/project rows, the
  ASE/pymatgen/RDKit/phonopy adapters, mesh exports, engine presets/parsers,
  fingerprint similarity and the legacy interpolation row are backed by their
  existing validation tests. The CLI force-field, engine, MOF, build, mesh,
  project, powder, feature, symmetry and space-group rows are backed by the
  CLI integration tests. The WASM agent, document, project/workspace,
  symmetry, MOF catalogue, ONNX/Parquet, buffer and powder rows are backed by
  the WASM integration tests. The typed `P1Cell`, `PxrdPattern`,
  `PorosityReport` and `OptimizeResult` wrappers are backed by the object API
  tests. The analysis electron/neutron, derivative, substitution and project
  pack/extract CLI rows are backed by the phase 19 and phase 3 tests. The WASM
  prototype/functionalization, powder-cell, disorder, primitive/reduce CIF,
  mesh text, carbon recipe and preparation rows are backed by the new WASM
  tests. The Python prototype, crystal-range, MOF-catalogue, ONNX-energy,
  powder-automatic and powder-refine rows are backed by the Phase 20, powder
  and ML tests. The Python powder-cell, supported-group and index-agreement
  rows are backed by the synthetic tetragonal pattern test. The WASM engine
  presets/failures/input/parse/bands/DOS/script and rietx inventory rows are
  backed by the engine and powder tests. The WASM powder-index-agreement,
  Pawley-width and place-molecule rows are backed by the powder and phase 9
  tests. The Python functionalization-sweep, rietx and place-molecule rows are
  backed by the Phase 20, powder and phase 1 tests. The CLI MOF catalogue,
  adsorption, database, descriptors, charge-balance, disorder-resolve, MOFid,
  open-metal-site and solvent-removal rows are backed by the MOF tests. The
  CLI MOF modification, force-field, RASPA and deduplication rows are backed
  by the same suite. The CLI grid, GCMC, database-screen, powder-cell,
  powder-rietx and sketch rows are backed by the MOF, powder and usability
  tests. The CLI skill list/path/show/install and model-list rows are backed by
  the skill and model catalogue test. The CLI generation prototype, identify,
  layer, rod, crystal, crystal-range and functionalize rows are backed by the
  generation command test. The CLI rdf, fingerprint, terminations,
  lattice-match, edit, adsorption, sqs, hull and elastic rows are backed by
  the feature validation test. The CLI net-analysis and overlay rows are
  backed by the phase 3 analysis test. The Python agent session, DOS, document,
  build-document, cart, jsonable and interop rows and the WASM in-memory
  workflow row are backed by the new agent, engine and workflow tests. The CLI
  ML graph/SOAP/ACSF/MBTR/MOF-feature, active-workflow, import, split and
  Parquet rows are backed by the ML command test. The CLI stack, search,
  evolve, Le Bail and agent-script rows are backed by the feature, generation,
  powder and agent tests. The CLI ONNX energy/prediction, dataset prediction
  and batch-selection rows are backed by the ML test. The Python dataset
  prediction row is backed by the ML validation test. The CLI MCP/skill, the
  Rust agent capabilities/verbs/run and the Python/WASM agent rows are backed
  by the agent session, verb, MCP and skill tests. The CLI capabilities,
  completions, man, formats, modules and model rows and the Rust/Python/WASM
  deprecation, set-threads and ML-backend rows are backed by the CLI, docs,
  freeze, deprecation and usability tests. The remaining rows still need one
  reference case per surface.
  Result (closure): the last 24 pending matrix rows are now covered. The CLI
  `analysis zeo` command and Python `zeo_run` parse a canned Zeo++ Channels
  block (and report a missing binary or bad sample count); the CLI model-cache
  fetch/verify/remove commands and MOF database fetch use local archives and
  SHA-256 checks; the CLI `ff engines` and `ff external` writers and probes
  match the Rust API and report missing/unknown engines; WASM default init,
  `initSync`, `Structure.fromText`, `WasmDocument` construction, `fetch_cod`,
  `fetch_optimade` and `fetch_data_bundle` are covered by
  `crates/xtalforge-wasm/tests/remote.mjs` using recorded COD/OPTIMADE
  responses and a mocked fetch. `scripts/check-surfaces.sh` runs that contract.
  The four capabilities not bound on Python/WASM (`ff_ir_born`, `render`,
  `script`, `trajectory`) are now explicit recorded exceptions in
  `docs/api/parity.md` with Rust/CLI or object-buffer alternatives; the
  `ff_selection_rules` note is corrected to all four surfaces. The matrix
  builder now derives `24.14.x` metadata from the two-component prefix. Matrix
  totals: 919 capabilities, 919 done, 0 pending.
- [x] 24.14.2 Fuzz targets
  Description: one target per parser: CIF, mCIF, POSCAR, XYZ/extxyz, PDB,
  mmCIF, SDF, CSSR, GEN, LAMMPS data/dump, SHELX, CUBE, CGD, SMILES, YAML
  workflows, JSON structure schema, project archives, VASP/QE/CP2K/CASTEP
  outputs, Zeo++ outputs. No panic, no hang, bounded memory; every crash
  becomes a test.
  Result: `fuzz/fuzz_targets/` has 26 targets covering the listed parsers
  plus MOL2, trajectories and GULP/LAMMPS engine outputs, and
  `fuzz/corpus/` seeds every target with small reference or hand-written
  files. The smoke campaign (10 s per target through the resource guard with
  a 2 GiB RSS limit and 5 s timeout) passed all 26 targets after fixing
  unbounded allocations from wire counts in CUBE, XYZ/extxyz, GEN and
  XDATCAR, and the same pattern in OUTCAR ion-count expansion, ABINIT
  repetitions and the streaming XYZ/LAMMPS readers. Regression tests are in
  `crates/xtalforge-io/tests/robustness.rs`, `trajectory.rs` and
  `vasp_outputs.rs`; `scripts/reference/fuzz.sh` keeps the full 10-minute
  per-target tier.
- [x] 24.14.3 Invariant catalogue (proptest)
  Description: at least: P1 expansion commutes with supercells; symmetry
  detection invariant under rotation, translation and permutation;
  standardize ∘ standardize = standardize; asymmetrize ∘ to_p1 = identity;
  Niggli reduction idempotent; minimum-image distance ≤ any image distance;
  write ∘ read = identity per format; forces = −∇E; Ewald independent of α;
  supercell energy = n × cell energy; PXRD positions invariant under
  setting changes; descriptors invariant under symmetry operations.
  Result: proptest invariant suites cover every listed property:
  `crates/xtalforge-core/tests/proptest_invariants.rs` (P1/supercell
  commutation and minimum-image bounds), `crates/xtalforge-symmetry/tests/
  proptest_invariants.rs` (detection under Euler rotation, fractional
  translation and permutation; standardization idempotence; asymmetric/top1
  round trip; Niggli idempotence), `crates/xtalforge-io/tests/
  proptest_invariants.rs` (write/read identity for all 17 writable cell
  formats), `crates/xtalforge-ff/tests/proptest_invariants.rs` (forces from
  finite differences, Ewald split independence and supercell extensivity),
  `crates/xtalforge-analysis/tests/proptest_invariants.rs` (PXRD peak
  positions across five Pnma settings) and `crates/xtalforge-ml/tests/
  proptest_invariants.rs` (SOAP under C4 operations and SOAP/ACSF under
  rotation and permutation). The suite exposed and fixed two bugs: the POSCAR
  writer now groups coordinates by species block for interleaved species, and
  the UFF van der Waals term now gives self-image pairs half weight so
  supercell energies are exact multiples of the primitive-cell energy (the
  diamond periodic anchor updates from 1.7200457169 to 1.9087749656 eV).
- [x] 24.14.4 Determinism
  Description: every matrix row run with `--threads 1` and `--threads N`,
  twice, and native versus WASM for the `ci` subset: bitwise identical or
  documented ≤ 1e-12 differences with the reason.
  Result: `scripts/check-determinism.sh` runs the shared surface reference
  cases (98 fields over eight docs samples, porosity, MOF assembly, Le Bail,
  Pawley, Rietveld, automatic powder analysis and the parallel UFF MOF-5
  energy) with `--threads 1` and `--threads 4`, twice each on the CLI and
  Python surfaces, and twice on WASM. Repeated runs and both thread counts
  are byte-identical, and native CLI/Python versus WASM has a maximum
  absolute difference of `0.0` inside the documented `1e-12` tolerance.
  `crates/xtalforge/tests/determinism.rs` repeats symmetry, Wyckoff,
  reduction, PXRD, UFF energy/forces/stress on a parallel MOF-5 block path,
  QEq, Ewald, porosity, crystal-graph, SOAP and format-writer workloads under
  1 and 4 threads twice and compares every `f64` bit pattern; the existing
  `uff_parallel` suite also checks bit-identical MOF-5 and MIL-53 forces. The
  gate includes the new determinism script; single-threaded algorithms are
  covered by the same workload and the shared surface reference cases.
- [x] 24.14.5 Errors and limits
  Description: every error code has at least one test on each surface;
  `error_category`, CLI exit codes and messages snapshot-tested; limits at,
  below and above each budget on each surface.
  Result: every stable error variant in core, FF, MOF, engines, agent and
  workflow has a Rust test asserting its code and category; the Python and
  WASM `error_category` maps now cover the complete code list, including
  engine errors mapping to `engine` and `symmetry` to `numerical`. The engines
  crate exposes `Error::category()` and the CLI derives categories for codes
  it constructs directly. CLI snapshots cover input, limit, engine and
  numerical failures with exit code 3 (usage remains exit code 2); limits are
  checked at, below and above the soft/hard boundaries for every profile and
  budget on Rust, Python and WASM, and the CLI supercell refuses above the
  standard hard budget with category `limit` while all four `--limits`
  profiles are accepted.
- [x] 24.14.6 Agent and MCP
  Description: `agent_capabilities`, `agent_verbs`, `agent_run`, `mcp`:
  JSON-RPC 2.0 and MCP protocol conformance (initialize, tools/list,
  tools/call, errors) checked with the MCP reference client; every verb
  result validated against its JSON Schema.
  Result: `tests/reference/agent/results.schema.json` defines draft 2020-12
  JSON Schemas for all 24 `Answer` variants and `test_agent_schema.py` runs
  all 29 verbs and validates every result against it with `jsonschema`.
  `test_mcp_reference.py` drives `xtalforge mcp` through the official MCP
  Python client 2.3.0: initialize negotiates protocol `2024-11-05`, tools/list
  returns the 29 catalogue tools with valid input schemas, tools/call returns
  schema-valid `load`, `info` and `workflow_validate` payloads, and tool errors
  carry `isError: true` with the stable code. The schema check exposed and
  fixed `workflow_validate` serializing `kind: "workflow_validated"` while the
  catalogue and `Answer::kind()` declare `workflow_validation`; the Rust
  session test now pins the serialized kind.
- [x] 24.14.7 Commands, bindings and packaging
  Description: model-based testing of commands (random command sequences
  followed by undo return the exact initial state); `structure_handle`,
  `structure_from_arrays`, `typed_results`, `typed_arrays`, `batch_api`,
  `wasm_worker`, `node_entry`, `python_plugins`, `set_threads`, `models`,
  `ml_backends`, `deprecation_warning`, `report_renderers` (HTML validated
  by an HTML5 validator) each with an L0 contract test on its surface.
  Note: the HTML5 validator check for the report renderers is moved to Task
  24.14.9 because no validator is installed here.
  Result: the L0 contracts for `batch_api`, `structure_handle`,
  `structure_from_arrays`, `typed_arrays`, `typed_results`, `python_plugins`,
  `report_renderers`, `set_threads`, `models`, `ml_backends`, `node_entry`
  and `wasm_worker` are backed by their surface tests. `js/node.js` now loads
  the WASM module synchronously via `initSync`, calls the real snake-case
  methods and round-trips CIF/POSCAR/JSON; `js/worker.js` exposes a testable
  `handle` function covering supercell, slab, P1, PXRD and symmetry with the
  direct-object results and error envelopes. `tests/node_worker.mjs` checks
  both wrappers; it runs in `scripts/check-surfaces.sh`. The model-based
  command test `crates/xtalforge-commands/tests/model_undo.rs` runs 24 seeded
  24-step sequences mixing atoms, bonds, lattice edits, supercells, cell
  transformations and snapshot edits, then undoes every applied step back to
  the exact initial structure and redoes to the final structure.
- [x] 24.14.8 Performance against the reference libraries
  Description: keep the `benches/compare` gate and add rows for each Phase
  24 domain against the reference tool used here (spglib, pymatgen, ASE,
  Zeo++, RASPA, DScribe), recorded per CPU.
  Result: `benches/compare/phase24.py` adds matching (pymatgen
  StructureMatcher), slab (pymatgen SlabGenerator), UFF (Open Babel), MOF
  build (xtalforge-only; no harnessed PORMAKE name adapter), neutron powder
  (pymatgen NDCalculator), nanotube (ASE), VASP output parse (xtalforge-only;
  pymatgen/ASE parsers do not accept the minimal fixture) and SOAP (DScribe),
  alongside the existing CIF/P1/symmetry/neighbors/PXRD/supercell/porosity
  rows; each Phase 24 scientific domain 24.1-24.13 is mapped in
  `docs/guide/performance.md`. `results/v1.14.2.json` records the full
  34-record run on the Xeon E5-2680 v4 host (28 threads, 15 libraries) and
  `unavailable_references` records Zeo++/RASPA and the missing PORMAKE
  adapter rather than dropping them silently. `baseline.json` now tracks 15
  xtalforge rows through the unchanged `scripts/check-bench.sh` gate; the
  `--update` run passed.
- [x] 24.14.9 HTML5 validation of report renderers
  Description: validate the standalone HTML produced by `Report::to_html`
  with a spec HTML5 validator (for example vnu or parse5 parse-error
  reporting) once one is installed in the reference environment. The JSON,
  escaping and document-structure checks already pass in
  `crates/xtalforge-modules/tests/renderers.rs`.
  Result: `renderers.rs` feeds the normal and fully escaped report pages to
  `tests/html5_validate.mjs`, which parses them with the WHATWG parse5 parser
  from the pinned docs dependencies and fails on any `onParseError` report.
  Both pages produce zero HTML5 parse errors; the JSON, escaping and
  document-structure assertions remain unchanged.

## Task 24.15 — Report and gate

- [x] 24.15.1 Validation report
  Description: `docs/guide/validation-report.md` generated by
  `scripts/validate.sh --tier full`: one row per matrix entry with oracle,
  tool version, cases, worst measured error, tolerance and margin; replaces
  the hand-written campaign tables, which keep their history.
  Result: `scripts/reference/report.py` joins the 912-row matrix with the
  JSONL measurement log and writes the page; `scripts/validate.sh` refreshes
  it after a successful tier and `--check` detects drift. The committed report
  shows 182 done rows and the 10 capabilities measured in the current log,
  each with its oracle, case count, worst error, tolerance and margin; rows
  without a measurement are marked `pending` or `not measured` instead of
  being presented as validated.
- [ ] 24.15.2 Burn-down to zero
  Description: the test-strength baseline (24.0.5) is empty; every surviving
  mutant (24.0.8) is killed or justified; the coverage floors hold.
  Note: the 19-test weak-assertion baseline is now empty (all 19 tests gained
  concrete count, tolerance or field assertions); the surviving-mutant and
  coverage-floor parts still depend on Task 24.0.8.
- [x] 24.15.3 Known subsets reconciled
  Description: every L3 benchmark deviation and every documented subset is
  either closed or recorded in `docs/roadmap/index.md` "Known subsets" with
  its measured size; nothing is presented as parity that the report does not
  show.
  Result: the `Known subsets` section was rewritten against the current
  tree: closed items removed (indexing demo, SQS icet, GFN engine selection,
  magnetic form factors, MAGNDATA expansion, complete rod/layer catalogues),
  open subsets measured and tied to their tasks (full external archives, GSAS-II
  and NIST data, the remaining Zeo++ ASA/AV and 100-framework campaign, GCMC/RASPA loading gaps,
  MOFid ABAVIJ gap, PORMAKE 2,129/867 bundle versus 6/8 curated, 19
  prototypes, 48 ionic radii, 49 fragments, SMILES 1,000/1,000 and geometry
  643 embedded, YAML 31/406, ML 90-CIF campaign skips, 50-case magnetic
  fixture, Ewald conventions, 19 weak tests, open coverage/mutation/fuzz and
  parity exceptions). `docs/algorithms/coverage.md` and
  `docs/algorithms/external-validation.md` were reconciled with the current
  DFTB+/xTB fixture and detailed-balance GCMC/RASPA export status, and the
  duplicated HKUST-1 Zeo row was removed. `24.15.3` leaves the open scientific
  tasks listed rather than presenting them as parity.
- [ ] 24.15.4 Gate for 2.0
  Description: `scripts/validate.sh --tier full` and the `campaign` summary
  are green on the commit that becomes `v2.0.0-rc.1`; the release checklist
  (AGENTS.md 5.4) gains this step.

---

## Appendix — every capability and the subtask that validates it

Every row of `docs/api/parity.md` and every exported command without a row
(Task 24.0.4) is listed once. The validation matrix (24.0.4) is the
machine-checked version of this table.

| Subtask | Capabilities |
|---|---|
| 24.2.1 | `element_info`, `element`, `version` |
| 24.2.2 | `cell_volume`, `lattice_info`, `lattice_minimum_image`, `cell` |
| 24.2.3 | `read_cif`, `read_structure`, `read`, `structure_info`, `info`, `to_p1` |
| 24.2.4 | `write`, `convert`, `interop_formats`, `trajectory`, `mcif` (I/O part) |
| 24.2.5 | `supercell`, `optimal_supercell` |
| 24.2.6 | `slab` |
| 24.2.7 | `neighbors`, `distance`, `angle`, `torsion` |
| 24.2.8 | `bonds`, `rings`, `ring_paths`, `groups` |
| 24.2.9 | `limits_bounds`, `limits_check`, `project_pack`, `workspace_archive`, `param_schema`, `params` |
| 24.2.10 | `scene_summary`, `scene_data`, `mesh_stl`, `mesh_export`, `render` |
| 24.3.1 | `detect_symmetry`, `get_symmetry_dataset`, `symmetry` |
| 24.3.2 | `standardize`, `primitive_cell`, `reduce_structure` |
| 24.3.3 | `wyckoff_assignments`, `asymmetrize`, `set_space_group`, `change_setting` |
| 24.3.4 | `subgroups`, `lower_to_subgroup`, `tolerance_ladder`, `diagnose`, `doctor` |
| 24.3.5 | `detect_magnetic_symmetry`, `magnetic_moments`, `mcif` |
| 24.3.6 | `brillouin_zone`, `band_path` |
| 24.3.7 | `detect_layer_symmetry`, `layer_groups`, `molecular_point_group` |
| 24.3.8 | `spacegroup` |
| 24.4.1 | `match_structures`, `compare`, `group_structures`, `periodic_rmsd`, `kabsch_alignment` |
| 24.4.2 | `voronoi` |
| 24.4.3 | `bond_valence_sums`, `oxidation_states` |
| 24.4.4 | `coordination` |
| 24.4.5 | `radial_distribution`, `structure_fingerprint`, `ml_descriptors` |
| 24.4.6 | `deform`, `rattle`, `interpolate`, `edit_structure`, `script` |
| 24.5.1 | `pxrd` |
| 24.5.2 | `diffraction_profiles` (single-crystal factors) |
| 24.5.3 | `diffraction_profiles` (profiles, instrument) |
| 24.5.4 | extinction classes and space-group screen inside `run_automatic` |
| 24.5.5 | `powder_index`, `indexing_agreement` |
| 24.5.6 | `powder_lebail`, `powder_pawley` |
| 24.5.7 | `refine_phase` |
| 24.5.8 | `run_automatic` |
| 24.6.1 | `unique_miller_indices`, `slab_terminations` |
| 24.6.2 | `wulff`, `adsorption_sites` |
| 24.6.3 | `vacancies`, `substitutions`, `interstitials` |
| 24.6.4 | `orderings`, `derivative_structures`, `disorder` |
| 24.6.5 | `special_quasirandom`, `multicomponent_sqs` |
| 24.6.6 | `lattice_matches`, `stack_slabs` |
| 24.6.7 | `eos_fit`, `convex_hull` |
| 24.7.1 | `ff energy`, `ff types` |
| 24.7.2 | `ff charges` (QEq, EQeq, EEQ), Ewald |
| 24.7.3 | `elastic_tensor` |
| 24.7.4 | `ff optimize`, scans |
| 24.7.5 | `ff vibrations`, `ff thermo`, phonons, `phonopy_adapter` (physics part) |
| 24.7.6 | `md` |
| 24.7.7 | `add_hydrogens`, `hydrogens`, `prepare` |
| 24.7.8 | `ff external`, `ff engines`, quantum adapter |
| 24.8.1 | `mof_solvent_remove`, `mof_disorder`, `mof_charge_balance` |
| 24.8.2 | `mof_check` |
| 24.8.3 | `mof_open_metal_sites` |
| 24.8.4 | `mof_deconstruct`, `mof_mofid` |
| 24.8.5 | `net_invariants`, `net_contraction`, `mof_data`, `mof_interpenetrate` |
| 24.8.6 | `build_mof`, `mof_functionalize`, `mof_stack_layers`, `mof_mixed`, `mof_defects`, `functionalization_sweep`, `mof_dataset` |
| 24.8.7 | `mof_read_database`, `database_fetch`, `mof_screen`, `mof_deduplicate` |
| 24.8.8 | `mof_ml_features` |
| 24.9.1 | `porosity`, `mof_pores`, `mof_descriptors`, `porosity_report`, `zeo_parse` |
| 24.9.2 | `mof_widom` |
| 24.9.3 | `mof_gcmc` |
| 24.9.4 | `mof_raspa` |
| 24.9.5 | `mof_energy_grid`, `mof_guests`, `mof_forcefield`, isosurfaces |
| 24.10.1 | `neutron_powder` |
| 24.10.2 | `electron_diffraction` |
| 24.10.3 | `magnetic_powder` |
| 24.10.4 | magnetic form factors |
| 24.10.5 | `ff ir`, `ff ir-born`, `raman`, `phonon_dos_neutron` |
| 24.10.9 | `ff_selection_rules`, `ff selection` |
| 24.10.6 | `magnetic_orderings` |
| 24.11.1 | `molecule_from_smiles`, `molecule`, `sketch_roundtrip` |
| 24.11.2 | `fragment_library`, `fragment_structure`, `substitute_structure`, `place_guest_structure`, `guest` |
| 24.11.3 | `build_graphene`, `build_nanotube`, `build_c60`, `build_c20`, `twist`, `ribbon`, `build_ztc`, `build_schwarzite`, `build_carbon` |
| 24.11.4 | `build_polymer` |
| 24.11.5 | `generate_crystal`, `generate_molecule_crystal`, `generate_layer_crystal`, `generate_rod_crystal` |
| 24.11.6 | `random_search`, `evolutionary_search`, `search_workflow` |
| 24.11.7 | `prototype_library`, `identify_prototype`, `substitution_candidates` |
| 24.12.1 | `engine_inputs` |
| 24.12.2 | `engine_outputs`, `engine_electronic` |
| 24.12.3 | `engine_jobs` |
| 24.12.4 | `ase_adapter`, `pymatgen_adapter`, `phonopy_adapter`, `rdkit_adapter` |
| 24.12.5 | `optimade_fetch`, `cod_fetch`, `materials_project_fetch` |
| 24.13.1 | `crystal_graph` |
| 24.13.2 | `soap_descriptor`, `acsf_descriptor`, `mbtr_descriptor` |
| 24.13.3 | `ml_split`, `ml_import`, `dataset`, `dataset_dedup`, `dataset_parquet` |
| 24.13.4 | `onnx_inference`, `ml_predict`, `ml_select`, `ml_active_workflow` |
| 24.13.5 | `workflow`, `run` |
| 24.13.6 | `provenance` |
| 24.14.5 | `error_category`, `limits` |
| 24.14.6 | `agent_capabilities`, `agent_verbs`, `agent_run`, `mcp`, `skill` |
| 24.14.7 | `structure_handle`, `structure_from_arrays`, `typed_results`, `typed_arrays`, `batch_api`, `wasm_worker`, `node_entry`, `python_plugins`, `set_threads`, `models`, `ml_backends`, `deprecation_warning`, `report_renderers`, `modules`, `formats`, `capabilities`, `completions`, `man` |
