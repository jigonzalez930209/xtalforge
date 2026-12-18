# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/) (pre-1.0: `0.0.x` until the first
essential release, then `0.x.y`).

## [Unreleased]

### Added

- Voronoi cell construction (Task 24.9.1, partial): cells are clipped only by
  the planes that cut them, in order of increasing distance, and the radical
  pore network grows its neighbour cutoff until the cell vertices certify that
  no farther atom can cut them. Zeo++ 0.3 parity is unchanged on the six
  fixture cases.
- Radical Voronoi pore diameters (Task 23.2.4, partial): `zeo_pore_geometry`
  builds the periodic power diagram over atom spheres, merges Voronoi vertices
  within 0.02 A, measures node/edge clearance from the generating atom centres
  and finds the largest free sphere from the maximum bottleneck non-zero
  lattice cycle. `PorosityReport`, `PoreDescriptors`, `mof_pores`,
  `mof_descriptors` and the CLI/Python/WASM `porosity` outputs now expose
  `di`, `df` and `dif` (`D_i`, `D_f`, `D_if`); `lcd` equals `di` and the
  existing `pld`/`pld_voxel` stay as the voxel compatibility value until 2.0.
  With the Zeo++ 0.3 radius table all 15 diameters on HKUST-1, MOF-5, ZIF-8,
  MOF-74 and UiO-66 match `network -res` within 1.4e-5 A (limit 0.05 A), and
  `VoronoiCell` now carries its polyhedron `edges`. Monte-Carlo `-sa`,
  `-vol` and `-volpo` estimates are now exposed by `monte_carlo_porosity`
  (`MonteCarloPorosityOptions`, `MonteCarloPorosity`) and as `mc_*` fields on
  `PorosityReport`, `PoreDescriptors` and the CLI/Python/WASM `porosity` and
  `mof pores` outputs; against Zeo++ 0.3 on the five MOFs and the pocket-shell
  fixture the worst relative errors are 0.51 % ASA, 1.21 % AV and 0.59 % POAV
  (2 % limit). Probe-inflated radical Voronoi channel classification excludes
  isolated pockets from the Monte-Carlo samples and exposes exact Zeo++
  `-chan` dimensionality as `zeo_channel_dimension` on `PorosityReport`,
  `PoreDescriptors` and every surface, plus the Rust
  `zeo_channel_dimension` helper; the fixture matches Zeo++ on all six cases.
  `radical_voronoi` keeps weighted sites with empty power cells as
  zero-volume placeholder cells. The 100-framework CoRE comparison and the
  2.0 default-name change remain open. Experimental benchmark LCD
  values were refreshed from the exact network where the old grid search
  differed (ZIF-8 11.70 A, MOF-74 11.57 A, MFI 6.40 A, LTA 10.56 A, FAU
  10.64 A, SOD 0.92 A).

- Playground on the object API, Phase 9 panels and parse-once benchmark
  (Task 23.3.5, closing Tasks 9.7.2 and 12.4.1): the playground parses each
  loaded structure once into the WebAssembly `Structure` handle and all
  panels use handle methods; six new `Features` panels cover compare, deform,
  Voronoi, Wulff, RDF and elastic, with pymatgen/ASE references in
  `tests/e2e/reference/features.py`/`reference.json` and six Playwright
  checks in `tests/e2e/test_features_ui.py`. The `Structure` handle gains the
  inspection, symmetry, scene, transform, feature, force-field and MOF
  methods (plus camelCase aliases), the tutorial and object/API pages
  document them, and `benches/compare` adds `parse_once` vs
  `parse_once_text` (twenty MOF-5 summary/bond calls: 197.5 ms vs 382.1 ms
  median, 1.94×; baseline updated).

- Python progress callbacks and interruption (Task 23.3.1):
  `powder_automatic`, `powder_lebail`, `powder_pawley`, `powder_refine`,
  `ff_optimize`, `porosity`, `mof_widom`, `mof_gcmc`, `random_search`,
  `evolutionary_search` and `Workflow.run` accept `progress=` (callable event
  dictionaries, `tqdm` bar/updater, or `True` for a `tqdm` bar) and release
  the GIL while running; callbacks check Python signals and
  `KeyboardInterrupt` cancels via the Rust `RunControl` before being
  re-raised. Additive Rust control variants cover every base entry point.
- Optional threaded WebAssembly package (Tasks 23.3.4 and 12.3.5):
  `xtalforge-wasm` gains the additive `threaded` feature and
  `scripts/build-wasm-threaded.sh` builds `xtalforge-wasm-threaded` into
  `pkg/threaded/` with `wasm-bindgen-rayon`, shared imported memory,
  `initThreadPool` and the `no-bundler` worker helper on a pinned nightly
  toolchain. `crates/xtalforge-wasm/tests/threaded.py` checks in a
  cross-origin-isolated Chromium page that the threaded package starts two
  Web Workers and returns identical structure, PXRD, supercell and UFF
  results to the single-threaded package. The default packages remain
  single-threaded.
- GSAS-II calculated PXRD validation (Task 24.5.1):
  `scripts/reference/diffraction/pxrd_gsas.py` records GSAS-II v5.11.2
  reflection tables for all 35 materials of the reference catalogue at six
  radiations (Cu Kα doublet-weighted average, Cu Kα1, Mo, Co, Cr and 0.5 Å;
  210 cases), with IT92 form factors, zero anomalous dispersion and the CIF
  isotropic/anisotropic ADPs. `validation_pxrd_gsas.rs` matches positions
  within 5.0e-9° after fixture rounding (1e-4° tolerance), exact
  multiplicities and normalized intensities within 0.033 on the 0-100 scale
  (1e-3 relative target).
- NIST SRM measured PXRD patterns (Task 24.5.1):
  `scripts/reference/materials/srm_patterns.py` downloads the NIST SRM 640f
  and 660c archives on demand and commits derived Kα1 peak positions for all
  20 archived patterns per SRM. `validation_pxrd_srm.rs` verifies the
  certified cells at 2.8e-14° and each measured pattern after one fitted zero
  shift at 0.025° raw-pattern precision (worst 0.0056° Si and 0.0211° LaB6);
  specimen displacement, axial asymmetry and measurement-temperature cells
  limit raw-pattern centroids and are documented as a deviation.
- CoRE MOF 2019 open-metal-site criterion (Task 24.8.3):
  `open_metal_sites` gains `OpenMetalCriterion::Core` (CLI `--criterion core`,
  Python `criterion="core"`, WASM options JSON), ported from the MIT
  `open_metal_detector` 2018.12.3 algorithm with the embedded Cordero covalent
  radii table. The 18-framework committed CoRE subset matches the published
  `Has_OMS` / `Open_Metal_Sites` columns exactly; the full 19,081-file archive
  reaches 19,077/19,081 presence agreement (99.979 %) and 19,075/19,081 exact
  element sets (99.969 %), with all six disagreements listed in
  `tests/reference/campaign/core_mof_oms.json`. The subset fixture also records
  mofchecker 0.9.6 and its three definition disagreements with the CoRE columns.
  The existing geometric Voronoi criterion remains the default.
- Measured-data source manifest (Task 24.1.5):
  `scripts/reference/materials/measured_sources.py` records seven measured
  sources (NIST SRM 640f/660c/676a, CPD PbSO4, RRUFF, GSAS-II tutorials, NIST
  ISODB, IZA and MAGNDATA) with their licences, citations, access URLs and
  on-demand download policies in `tests/reference/materials/measured_sources.json`,
  and the certified SRM cells in `tests/reference/materials/srm_certificates.json`.
  The external-validation and validation pages now carry the licence rows;
  `validation_pxrd_srm.rs` checks the manifest and reproduces the certified
  Si, LaB6 and Al2O3 Bragg line positions within 1e-4 degree (worst recorded
  measurement). No unredistributable measured file is copied into the tree.
- Campaign archives (Task 24.0.7):
  the full tmQM release is streamed through xtalforge and ASE (108,541
  records, 7,217,465 atoms, zero count or stoichiometry differences), and the
  seeded COD sample records zero volume failures with its density,
  space-group and unsupported-input exceptions explicit. The full QMOF run is
  recorded at zero failures with 578 known space-group differences. The full
  CoRE archive is recorded at 19,081 files with zero volume/density
  differences, 590 space-group differences and zero regressions; all four
  archive summaries are committed under `tests/reference/campaign/`.
- Widom insertion validation (Task 24.9.2):
  the guest energy sums every periodic image inside the cutoff and
  `mean_energy_error` is the block error of the Boltzmann-weighted mean energy
  instead of the raw overlap-dominated samples. `scripts/reference/mof/widom.py`
  now runs RASPA 2.0.50 Widom mode with the exported force field for CH4, CO2
  and N2 on five CoRE MOF 2019 frameworks (AHOKAJ, AGUWUV, ABAVIJ, ELOFIU and
  IRISAD01) at 298 K, 1,000 cycles and 50,000 in-tree insertions. Both sides
  use direct truncated Coulomb/LJ at 15 A with no tail corrections; all 15
  runs exit 0 with zero warnings. `tests/reference/mof/widom.json` and
  `validation_widom.rs` record both estimates and check the Henry coefficient
  and mean energy within 3 combined standard errors (worst 0.622 sigma and
  2.699 sigma); the large charged-probe block errors are recorded explicitly.
- Campaign driver progress (Task 24.0.7):
  `scripts/reference/campaign/run.py` now accepts `--tier campaign`, uses a
  process pool and can compare through the Python binding as well as the CLI;
  `download.py` retries transient failures and extracts the nested QMOF
  archive. The full QMOF archive was compared (20,372 files, zero volume or
  density differences, 578 known space-group differences, zero regressions).
- RASPA export parity (Tasks 24.9.4 and 23.2.3):
  `scripts/reference/mof/raspa.py` runs the unmodified export for HKUST-1,
  MOF-5, ZIF-8, MOF-74 and UiO-66 with CH4 at 298 K and 1 bar in RASPA
  2.0.50. Every run exits 0 with zero warnings, and the host-adsorbate
  loading and energy agree within 2.34 and 2.32 combined standard errors
  (`tests/reference/mof/raspa.json`, `validation_raspa.rs`). The export now
  selects the same truncated direct-Coulomb/LJ model as the in-tree GCMC,
  fixes `RandomSeed`, and chooses enough unit cells from the perpendicular
  cell heights. `IsothermPoint` gained the block `mean_energy_error`.

- GSAS-II profile-function validation (Task 24.5.12):
  `tests/reference/diffraction/profiles.json` (from
  `scripts/reference/diffraction/profiles.py`) records GSAS-II v5.11.2
  pseudo-Voigt, TCH and FCJ profile values. `validation_profiles_gsas.rs`
  matches pseudo-Voigt within 5.1e-7 relative, TCH FWHM/mixing within 2.1e-8
  and TCH profiles within 3.9e-7, and matches the FCJ convolution from the
  GSAS-II source built in its documented `CP = DP` double-precision mode
  (stock single precision loses about 1e-4 near the axial endpoint). Added
  `pseudo_voigt_value`, `fcj_voigt_value` and `Tch::value` GSAS-II-compatible
  evaluators in degrees; `Tch::width` now uses `Gamma_L / Gamma` for the TCH
  mixing as `PSVOIGT` does.
- GSAS-II magnetic powder validation (Task 24.10.3):
  `scripts/reference/materials/magnetic_structures.py` generates explicit P1
  magnetic cells from the committed MnO, NiO and α-Fe2O3 structures (2x2x2
  type-II AFM `k = (1/2, 1/2, 1/2)` for MnO/NiO and a `k = 0` collinear AFM
  model for hematite); `scripts/reference/materials/magnetic_powder_gsas.py`
  records GSAS-II v5.11.2 magnetic-phase peaks in
  `tests/reference/materials/magnetic_powder_gsas.json`.
  `validation_magnetic_powder_gsas.rs` uses the fixed-domain
  `domain_average = false` projection and matches every peak to 3.6e-14
  degree, 8.9e-16 Angstrom d-spacing, exact multiplicity and 1.9e-4 relative
  normalized intensity (tolerance 1e-3).
- GSAS-II Le Bail/Pawley validation (Task 24.5.14):
  `tests/reference/diffraction/lebail_pawley.json` (from
  `scripts/reference/diffraction/lebail_pawley_gsas.py`, with the committed
  synthetic CsCl patterns generated by `synthetic_cscl.py`) records GSAS-II
  v5.11.2 Le Bail and Pawley results. `validation_lebail_pawley_gsas.rs`
  matches Le Bail Rwp within 0.075 percentage points and intensities within
  0.075 esd, and Pawley cell and zero shift within 0.023 combined esd, Rwp
  within 0.0005 percentage points and intensities within 0.058 combined esd.
  `background_envelope` now uses the correct SNIP log transform
  `ln(ln(sqrt(I + 1) + 1) + 1)`, preserving a constant baseline instead of
  collapsing it to zero before Le Bail subtraction. Measured patterns are not
  redistributed and remain with Task 24.5.15.
- Charge-model validation (Task 24.7.9):
  `tests/reference/materials/charges.json` (from
  `scripts/reference/materials/charges.py`) records Open Babel 3.1.1.23 QEq,
  dftd4 3.6.0 periodic EEQ2019 and the EQeq authors' program (commit
  64bcfdd9c23f) on five molecules and all 18 committed CoRE MOF 2019
  frameworks. `validation_charges.rs` matches QEq within 1.2e-5 e (after
  documenting Open Babel's opposite charge-transfer sign; RASPA 2.0.50 has no
  QEq), EEQ within 2.8e-8 e and EQeq within 2.1e-4 e. QEq now uses the
  Gaussian-screened kernel and screening radii from the Rappé-Goddard table
  (`data/qeq.json`); EQeq uses the reference NIST ionisation table and charge
  centres (`data/eqeq.json`), dielectric 1.2 and `k = 14.4` consistently in
  `ff charges` on CLI, Python and WASM; EEQ and its Ewald helper use `libm`
  erf/erfc. The report-only DDEC6 mean absolute errors are 5.152 e (QEq) and
  0.464 e (EQeq).
- Energy grids, guests and isosurface validation (Task 24.9.5):
  `tests/reference/materials/adsorption_energy.json` (from
  `scripts/reference/materials/adsorption_energy.py`) records the cited TraPPE,
  Sun/Siepmann and SPC/E guest tables, Rappe et al. 1992 UFF host rows and a
  RASPA 2.0.50 `MakeASCIGrid` for CH4 on carbon in a 32 A cube (10x10x10
  points, cutoff 15 A, truncated unshifted LJ, zero warnings).
  `validation_adsorption.rs` checks guest/UFF parameters exactly, compares
  `guest_energy` with an independent direct sum for all five guests at 1,000
  random positions and orientations within 1e-8 relative, checks all 1,000
  charged-framework CO2 grid values at 1e-8 relative, and matches the RASPA
  grid within 1e-5 relative. The guest table was corrected where it did not
  match its sources: N2 now uses the central dummy charge (+0.964), H2 the
  TraPPE three-site quadrupole (+0.47 H / -0.94 X), and SPC/E water its
  1.0 A / 109.47 degree geometry. `isosurface` now runs classic marching
  cubes with the scikit-image 0.26.0 BSD-3 triangle table embedded in
  `crates/xtalforge-analysis/data/marching_cubes_tri.bin`;
  `tests/reference/materials/isosurfaces.json` and
  `validation_isosurface.rs` match scikit-image area and enclosed volume
  within 1e-6 relative on three sphere grids.
- GSAS-II neutron powder cross-check (Task 24.10.7):
  `scripts/reference/materials/neutron_powder_gsas.py` runs GSAS-II 5.7.3
  (revision 5851) on the four P1 neutron cells of `neutron_powder.json`
  (NaCl, Si, CaF2, LiH) using the shared NIST scattering lengths, Uiso = 0
  and zero shift 0, and writes
  `tests/reference/materials/neutron_powder_gsas.json`.
  `validation_neutron_gsas.rs` matches every reflection family within 1e-4
  degree, 1e-6 A d-spacing, exact multiplicity and 1e-3 relative normalized
  intensity (measured errors below 1e-12 degrees / 1e-10 relative).
- Reference molecules and linear point groups (Task 24.1.4):
  `scripts/reference/materials/molecules.py` (data in `molecules_data.py`)
  now commits 17 molecules: 12 NIST CCCBDB Release 22 experimental geometries
  with per-molecule citations, DOIs and URLs under
  `tests/materials/molecules/cccbdb/`, the RDKit BDC/BTC/porphine linkers,
  analytic ferrocene and ideal C60. `validation_molecules.rs` verifies every
  input digest and matches pymatgen `PointGroupAnalyzer` exactly on all 17.
  `molecular_point_group` now classifies linear molecules as `C*v`/`D*h`
  with zero operation counts (finite operation-list APIs reject them), and
  its non-collinear reference pair uses perpendicular distance so small
  experimental molecules at a 0.3 A tolerance are not mistaken for linear.
  CLI, Python and WASM tests cover CO2 and HCN.
- Weak-assertion burn-down (Task 24.15.2): all 19 tests in the
  `test-strength-baseline.json` baseline now assert concrete counts,
  tolerances, exact fields or structural values instead of only finiteness,
  emptiness or sign, and the committed baseline is empty. The remaining
  coverage-floor and mutation-analysis clauses of Task 24.15.2 stay tied to
  Task 24.0.8.
- Experimental MOF and zeolite benchmarks (Task 24.9.6):
  `tests/reference/materials/experimental_benchmarks.json` (from
  `scripts/reference/materials/experimental_benchmarks.py`) records published
  BET areas and pore sizes with DOIs for six prepared MOFs and four simplified
  zeolites alongside xtalforge geometric values at a 1.82 A nitrogen probe and
  1.5 A grid. `validation_experimental.rs` verifies input digests and
  repeatability, and `scripts/reference/report.py` appends the reported
  deviations table to the validation report: geometric ASA is +50-197 % above
  BET for accessible frameworks, MOF LCD matches around -9.5 % to +0.4 %, and
  zeolite PLDs are 9-25 % low (SOD inaccessible with extra-framework ions).
- RCSR CGD, IZA and catenation validation (Task 24.8.5):
  `tests/reference/materials/rcsr_cgd.json` (from
  `scripts/reference/materials/rcsr_cgd.py`) records the expansion of all
  2,909 keyed RCSR CGD entries using gemmi 0.7.5 3-D groups and the 17 plane
  groups (136,800 nodes, 284,887 edges, 68 keyed ambiguous names in 33 shared
  fingerprint groups), the four simplified IZA CIFs and the cited Blatov
  catenation cases. `validation_rcsr_cgd.rs` identifies every keyed net as
  itself, checks LTA/FAU/SOD as `lta`/`fau`/`sod` (MFI is absent from the
  2019-06-01 snapshot and returns `unknown`), validates LTA/FAU T-net
  contraction and the Blatov Classes Ia/IIa/III; `validation_interpenetration.rs`
  matches the recorded MOF-5/ZIF-8 twofold site counts 212/276 with cell, P1
  form and shifted positions. Fixed the two-connected contraction shift
  composition (outgoing minus incoming) discovered by the IZA contraction
  check. The validation matrix rows for `net_invariants`, `net_contraction`
  and `mof_interpenetrate` now point at these fixtures.
- Phase 24 performance rows (Task 24.14.8): `benches/compare/phase24.py` adds
  matching, slab, UFF, MOF build, neutron powder, nanotube, VASP parse and
  SOAP benchmarks with pymatgen, Open Babel, ASE and DScribe references,
  recording unavailable Zeo++/RASPA/PORMAKE comparisons explicitly.
  `benches/compare/results/v1.14.2.json` holds the 34-record run on the Xeon
  E5-2680 v4 host; `baseline.json` now gates 15 xtalforge rows including all
  eight new ones, and `docs/guide/performance.md` maps every Phase 24 domain
  24.1-24.13 to its row.
- Known-subsets reconciliation (Task 24.15.3): the roadmap "Known subsets"
  section now records every open documented subset and accepted L3/deviation
  with its measured size and closing task, removing closed items; the
  coverage and external-validation algorithm pages were brought in line with
  the recorded DFTB+/xTB fixture, detailed-balance GCMC and runnable RASPA
  export, and the duplicated Zeo++ table row was removed.
- Magnetic ordering enumerator validation (Task 24.10.6):
  `tests/reference/materials/magnetic_orderings.json` (from
  `scripts/reference/materials/magnetic_orderings.py`) records pymatgen
  2026.10.24 `MagneticStructureEnumerator` counts and moment configurations
  for hcp Fe, rutile MnO2 and a P1 two-iron cell, normalised onto the input
  site order. `validation_magnetic_orderings.rs` matches the count exactly
  and every moment configuration at 1e-9, with the ferro/antiferro kind, on
  the primitive two-magnetic-site cells where the enumerator's
  ferromagnetic/antiferromagnetic strategies enumerate the same fixed-cell
  classes.
- Derivative-structure and ordering validation (Task 24.6.4):
  `tests/reference/materials/derivatives_enumlib.json` (from
  `scripts/reference/materials/derivatives_enumlib.py`) records enumlib 2.0.6
  `part` counts for fcc/bcc binary and ternary parents through index 8 and
  hcp binary/ternary parents through index 4 (8 atoms per cell); the
  fcc/bcc binary and ternary counts equal Hart-Forcade Tables V and VII
  (PRB 77, 224115) and the hcp binary counts equal Table II (PRB 80, 014120).
  It also records pymatgen `EnumerateStructureTransformation`
  fixed-occupancy counts, pymatgen disorder composition/density/site data, and
  six ranked `OrderDisorderedStructureTransformation` Ewald energies for a
  Na/Ca/Cl cell. `validation_derivatives.rs` matches every count exactly,
  occupancies and composition at 1e-6, density at 1e-4 relative, and the
  ranked Ewald energies in the same order at 1e-8 eV absolute. The derivative
  enumerator now works with symmetry-group orbits (parent point-group
  supercell representatives, parent operations preserving the supercell,
  superperiodic filter, stabilizer counts) and adds `DerivativeMode`
  (`occupancy`, `full`, `part`; CLI `--mode`, Python `mode=`, WASM trailing
  `mode`); fixed-occupancy counts match pymatgen globally across disorder
  groups. `orderings` now groups sites by occupancy composition, rounds summed
  occupancies to integer species counts with vacancies, and prefers explicit
  site charges, matching pymatgen ranking; duplicate removal and sorting are
  unchanged. The analysis Ewald sum uses `libm::erfc`, the CODATA Coulomb
  constant and an accuracy-driven splitting parameter, reaching about 1e-9 eV
  against pymatgen. The existing Rust, Python, WASM and CLI surface tests keep
  their coverage and the new mode/rounding counters are pinned.
- `sci-form` GFN calculator selection on every surface (Task 23.3.3):
  `--engine` on the CLI and `engine=`/`engine` on Python and WASM select
  `uff`, `gfn0`, `gfn1` or `gfn2` for energy, optimization, vibrations,
  thermodynamics, IR, selection rules, preparation and `Structure.ff_energy`;
  the CLI, Python wheel and full WASM package enable the `sci-form` feature
  (with `getrandom/js` for wasm32). Removes the parity exception and adds
  GFN0/GFN1/GFN2 water-energy and GFN2 optimization tests on all surfaces.
- Real external-engine validation (Task 24.7.8):
  `tests/reference/materials/external_engines.json` records 29 cases from
  recorded DFTB+ 25.1 (`mio-1-1`) runs on methane, water, benzene and the BDC
  linker fragment, xTB 6.8.0 GFN2 runs on those plus the 8-atom Si cell, and
  xTB GFN0/GFN1/GFN2 energies on twenty organic molecules. The committed
  fixture checks engine-raw energies and forces at 1e-12 relative, ASE 3.29.0
  `Dftb` agreement at 1e-7 relative (CODATA constant difference), and
  in-process GFN0/GFN1/GFN2 agreement within 1e-6 Eh. Fixed xTB's integer
  `--chrg` formatting, added `--grad` plus `$grad` gradient-file parsing in
  `XtbCalculator`, and added `WriteResultsTag = Yes` to `write_dftb_hsd` for
  ASE `results.tag` compatibility. Covered by
  `crates/xtalforge-ff/tests/validation_external_engines.rs`.
- Cross-surface validation closure (Task 24.14.1): the last 24 validation
  matrix rows are covered by
  `crates/xtalforge-cli/tests/{analysis_zeo,external_engines,models_cache}.rs`,
  the extended `mof_platform.rs` and Python `test_mof_platform.py`, and the
  WASM `remote.mjs` contract (default/`initSync` init, `Structure.fromText`,
  `WasmDocument`, recorded `fetch_cod`/`fetch_optimade` and gzip
  `fetch_data_bundle`). `scripts/check-surfaces.sh` runs the WASM contract.
  The matrix is **919/919 done** with zero pending rows, and the four
  remaining Python/WASM gaps (`ff_ir_born`, `render`, `script`, `trajectory`)
  are recorded as explicit exceptions in `docs/api/parity.md` with their
  CLI/Rust alternatives. `scripts/reference/matrix/build.py` now resolves
  `24.14.x` metadata from the two-component prefix instead of `24.1`.
- Engine output and electronic-structure validation (Task 24.12.2):
  `tests/reference/materials/engine_outputs.json` (from
  `scripts/reference/materials/engine_outputs.py`) records four unmodified
  ASE 3.29.0 and pymatgen 2026.10.24 VASP outputs under
  `crates/xtalforge-engines/tests/fixtures/engines/external/`. The parsers
  and electronic analysis match energies, forces, stresses, Fermi levels,
  Fe magnetization, k-points, weights, eigenvalues, occupations, gaps,
  spin-resolved DOS grids, integrated DOS and independently fitted effective
  masses at 1e-12 relative. Fixed OUTCAR `POTCAR` element fallback, negative
  force coordinates, `energy(sigma->0)` per ionic frame and the `tot`
  magnetization column; fixed nested XML eigenvalue/DOS sets, in-calculation
  DOS/Fermi parsing, DOS spin channels and window-local k-path monotonicity
  for effective masses.
- Phonopy-spectroscopy intensity validation (Task 24.10.10):
  `tests/reference/materials/phonopy_spectroscopy.json` records
  skelton-group/Phonopy-Spectroscopy commit `316fbf4` Born-charge IR
  intensities for two diatomic and three water modes, and one Raman case with
  three two-point dielectric-tensor derivatives and scalar activities.
  `crates/xtalforge-ff/tests/validation_phonopy_spectroscopy.rs` matches all
  five IR sticks and all three Raman activities at 1e-12 relative after the
  documented km/mol conversion and factor-45 Raman convention.
- Remote fetcher validation (Task 24.12.5):
  `tests/reference/materials/remote_fetchers.json` records two COD responses,
  an OPTIMADE `mp-149` response and a Materials Project `mp-149` response;
  pymatgen and the xtalforge matcher confirm every fetched structure equals
  its catalogue CIF at RMS <= 1e-6 A. The `--live` mode of
  `scripts/reference/materials/remote_fetchers.py` queried all 35 COD IDs of
  the materials catalogue and matched 35/35 structures, including retries
  for transient HTTP resets. `materials_project_fetch` now reuses cached
  `<id>.json` responses. Covered by `crates/xtalforge/tests/
  validation_fetchers.rs` and `crates/xtalforge-cli/tests/
  fetch_validation.rs`, which serves all three CLI fetchers from recorded
  responses without network; the matrix moves 895 rows to `done`.
- Random-crystal validation and complete rod-group catalogue (Task 24.11.5):
  `tests/reference/materials/random_crystals.json` (from
  `scripts/reference/materials/random_crystals.py`) records 230 space groups
  (binary and ternary compositions), 80 layer groups, 75 rod groups and 11
  water molecular crystals, validated with spglib 2.8.0, PyXtal 1.1.5 and ASE
  3.29.0 for group identity, Wyckoff orbit multiplicities, rod invariance and
  the 1.0 A minimum distance. Acceptance over three seeds matches PyXtal
  closely (xtalforge 1307/1380 space, 478/480 layer, 449/450 rod at 64
  attempts; PyXtal 1380/1380, 480/480, 450/450 at `max_count=10`). The rod
  catalogue now holds all 75 rod groups with full operations and Wyckoff maps
  in `crates/xtalforge-generation/data/rod_groups.json` (PyXtal 1.1.5, MIT),
  the rod generator selects Wyckoff orbits, and layer slabs sit at `z = 1/2`
  within `±LAYER_Z_SPAN = 0.15` so spglib detects the aperiodic layer group;
  covered by `crates/xtalforge-generation/tests/validation_random_crystals.rs`.
- Engine input-set validation (Task 24.12.1):
  `tests/reference/materials/engine_inputs.json` records 15 VASP, QE, CP2K,
  LAMMPS and GULP presets parsed with pymatgen 2026.10.24 and ASE 3.29.0,
  key-by-key comparisons with `MPRelaxSet`/`MPStaticSet`, and zero-step dry
  runs with real `pw.x` 7.6 (SSSP 1.1.2) and `lmp` 2025.07.22. Covered by
  `crates/xtalforge-engines/tests/validation_inputs.rs` and the reproducible
  `scripts/reference/materials/engine_inputs.py` generator.
- Engine job-script validation (Task 24.12.3):
  `tests/reference/materials/engine_jobs.json` records SLURM and PBS scripts
  that pass `shellcheck` 0.11.0 with empty output and `bash -n`, plus six
  committed failing and normal engine logs covering every failure code.
  `crates/xtalforge-engines/tests/validation_jobs.rs` checks the recorded
  digests, script text, syntax, shellcheck when available and failure
  classifications.
- SQS validation against icet (Task 24.6.5):
  `tests/reference/materials/sqs_icet.json` records icet 4.0 `ClusterSpace`
  cluster vectors for xtalforge binary and two-sublattice SQS structures and
  the objective of icet's exhaustive SQS at the same size and cutoffs. The
  binary fcc Na/K pair correlations and triplet match icet at 1e-10 and the
  xtalforge objective `0.0277778` beats icet's `0.04`; the two-sublattice
  case matches zero correlations and beats icet's `0.015625`. Covered by
  `crates/xtalforge-analysis/tests/validation_sqs_icet.rs` and the
  reproducible `scripts/reference/materials/sqs_icet.py` generator.
- Global-search validation and search fixes (Task 24.11.6):
  `crates/xtalforge-generation/tests/validation_global_search.rs` recovers
  the LJ13 (-44.326747 vs -44.326801) and LJ38 (-173.928067 vs -173.928427)
  minima within 1e-3 eV, diamond Si (A4) and rock-salt NaCl (B1) with UFF,
  proves four concurrent deterministic runs match, and checks that random,
  evolutionary and file-backed search checkpoints resume to identical final
  hits. Cut-and-splice crossover now takes complementary halves after
  recentring both parents, duplicate children are rejected against parents
  and siblings, and checkpoint chunks replay the seed prefix to make resume
  exact.
- Parser fuzzing and bounded-memory hardening (Task 24.14.2): `fuzz/` now has
  26 targets covering CIF/mCIF/mmCIF, POSCAR, XYZ/extxyz, PDB, SDF, CSSR, GEN,
  LAMMPS data/dump/log, SHELX, CUBE, CGD, MOL2, trajectories, SMILES,
  YAML/JSON workflows, JSON structures, project archives, VASP/QE/CP2K/CASTEP
  outputs, GULP/LAMMPS engines and Zeo++ outputs, with a small committed seed
  corpus for every target. A bounded smoke run of all 26 targets found and
  fixed allocations driven by untrusted counts in CUBE, XYZ/extxyz, GEN,
  XDATCAR, OUTCAR, ABINIT and the streaming XYZ/LAMMPS readers; regressions
  are covered by `crates/xtalforge-io/tests/robustness.rs`,
  `trajectory.rs` and `vasp_outputs.rs`.
- Cross-tool format validation (Task 24.2.4): `tests/reference/core/formats.json`
  records reference files from ASE 3.29.0, pymatgen 2026.10.24, gemmi 0.7.5,
  RDKit 2026.9.3 and Open Babel 3.1.1 for all structure formats, extxyz
  columns, an ASE cube, an ASE XDATCAR and a trajectory. The Rust, Python and
  CLI validation suites cover bidirectional round trips and every writable
  format. Fixes found by the campaign: CIF writes H-M and IT-number tags for
  ASE, PDB writes correctly aligned `CRYST1` columns for gemmi, SHELX writes
  element-symbol labels and plain occupancies, cube files use the Gaussian
  header and z-fastest ordering with 17-digit values (data bitwise equal to
  ASE), XDATCAR accepts repeated ASE headers and has a `write_xdatcar`
  writer, CSSR accepts Open Babel headers/labels, and the CLI/Python JSON
  entries accept pymatgen JSON alongside core structure JSON.
- Prototype and substitution validation against pymatgen (Task 24.11.7):
  the catalogue uses 19 exact AFLOW Strukturbericht labels (B8_1, D0_3,
  E2_1, L1_0, L1_2, L2_1) with legacy short aliases, and the L1_0 CuAu cell
  is corrected to a = 2.8 A and c = 3.67 A. `tests/reference/materials/
  prototypes.json` records `AflowPrototypeMatcher` results for all 19
  prototypes and `SubstitutionPredictor` candidate sets on a lambda table
  derived from the same Shannon radii for B1, B2, C1 and E2_1 at tolerances
  0.15 and 0.4; labels, identification and substitution sets match exactly.
  Substitution mismatch now uses the symmetric relative radius difference.
- Automatic family ranking and refinement esd calibration (Task 24.5.16):
  `index_pattern` ranks by an error class (20%, 40% or 60% of the tolerance),
  a 95% completeness class, symmetry and coverage; filters overfit cells
  whose mean position error exceeds the best in the class by a tenth of the
  tolerance and cells below one twentieth of the best `M20`; and matches
  reflections in a tolerance-padded `Q` window while keeping the figures of
  merit inside the observed range; diagonal integer supercells are dropped
  before ranking. `run_automatic` refines the detected peaks before indexing
  and selects the Pawley result from the first ranked leading-cell row, so exact
  cubic Si and hexagonal ZnO reach their true cell, family and space-group
  class (Fd-3m and P6_3mc). `refine_phase` uses small central-difference steps
  for the complete-model Jacobian and floors the reduced chi-squared
  covariance scaling at one; 200 seeded Poisson Si patterns give `cell.0`
  z-scores within the 0.15 mean and standard-deviation tolerance.
- Determinism gate (Task 24.14.4): `scripts/check-determinism.sh` repeats the
  shared CLI/Python/WASM surface reference cases with 1 and 4 threads and
  twice per thread; runs are byte-identical and native versus WASM has a 0.0
  maximum absolute difference within 1e-12. A Rust workload repeats symmetry,
  Wyckoff, reduction, PXRD, parallel UFF energy/forces/stress, QEq, Ewald,
  porosity, crystal-graph, SOAP and writer results across thread counts and
  checks every f64 bit pattern. The local gate runs the script.
- Agent result schemas and MCP conformance (Task 24.14.6):
  `tests/reference/agent/results.schema.json` defines draft 2020-12 schemas
  for all 24 answer variants, all 29 verbs are executed and validated with
  `jsonschema`, and the official MCP Python client 2.3.0 checks initialize,
  tools/list, tools/call and coded tool errors against `xtalforge mcp`.
  `workflow_validate` now serializes `kind: "workflow_validation"` to match
  the catalogue and `Answer::kind()`.
- Full crystal-graph campaign (Task 24.13.1): all 90 corpus and CoRE CIFs at
  a 4.5 A cutoff are compared against pymatgen `get_all_neighbors` and ASE
  `neighbor_list`; all 89 readable structures match on nonzero edge sets,
  images and 1e-9 A distances. The malformed CIF and the coincident split-site
  zero-length edge convention of CFA1 are recorded explicitly. `max_neighbors`
  now keeps the shortest outgoing edges with deterministic
  `(target, image)` tie-breaking.
- Property invariant catalogue (Task 24.14.3): proptest suites across core,
  symmetry, IO, force fields, analysis and ML cover P1/supercell commutation,
  symmetry detection under rotation/translation/permutation, standardization
  and Niggli idempotence, asymmetric expansion, minimum-image bounds,
  write/read round trips for all writable cell formats, forces = -grad E,
  Ewald split independence, supercell extensivity, PXRD setting invariance and
  SOAP/ACSF symmetry invariance. The tests found and fixed two defects: the
  POSCAR writer now groups interleaved species into their declared blocks, and
  UFF self-image van der Waals pairs now carry half weight so supercell
  energies are extensive; the diamond periodic anchor is now 1.9087749656 eV
  and the pinned Python UFF surface values were refreshed to the new
  self-image energies.
- CoRE MOF deduplication against pymatgen (Task 24.8.7): the 18-framework
  CoRE MOF 2019 subset plus two translated copies reproduces pymatgen
  StructureMatcher's exact partition (two paired classes and sixteen
  singletons); the fixture records the input digests and reference groups.
- Error taxonomy and limit validation (Task 24.14.5): `xtalforge_engines`
  exposes `Error::category()`, CLI error construction derives categories from
  stable codes, and Python/WASM `error_category` covers the complete code list
  including engine and numerical errors. New Rust tests check every error
  variant's code/category across core, FF, MOF, engines, agent and workflow;
  CLI snapshots cover input, limit, engine and numerical failures; limits at,
  below and above every soft/hard boundary are checked on Rust, Python, WASM
  and the CLI supercell path.
- HTML5 validation of report renderers (Task 24.14.9): the normal and fully
  escaped `Report::to_html` pages are parsed with the WHATWG parse5 parser
  from the docs dependency tree and produce zero HTML5 parse errors.
- Validation scope reconciliation (Tasks 24.5.5, 24.5.8, 24.7.2, 24.7.3 and
  24.7.5): the indexing exact-pattern checks, automatic pipeline and
  synthetic-truth calibration, Ewald validation, elastic derived moduli and
  LJ analytic constants plus ASE vibration/thermochemistry checks are closed;
  robustness, LAMMPS, charge-model, GSAS-II and phonopy follow-ups remain in
  their dedicated tasks 24.5.13, 24.5.16, 24.7.9, 24.7.10 and 24.7.12.
- Reading and carbon validation closure (Tasks 24.2.3 and 24.11.3): the
  internal reading/P1 corpus checks and all carbon builders, fullerenes,
  twists, ribbons, recorded ZTC/schwarzite goldens and disordered-carbon
  recipe are validated across the surfaces; the full CoRE/QMOF/tmQM archive
  campaigns stay in Task 24.0.7 and the unavailable Crystal-Builder ZTC and
  schwarzite reference distributions stay in Task 24.11.9.
- IR, Raman and neutron phonon DOS validation closure (Tasks 24.10.5 and
  24.10.9): the neutron-weighted LJ argon DOS matches phonopy at 4.2e-6,
  fixed-charge and Born-charge IR plus Raman powder spectra are validated,
  and `selection_rules` reproduces the C2v water 3/3, Td methane 6/9 and Oh
  SF6 6/6 counts with mutual exclusion on all four surfaces. The
  phonopy-spectroscopy intensity comparison is split into Task 24.10.10
  because that package is not installed here.
- Model-based command undo (Task 24.14.7): 24 seeded 24-step command
  sequences mixing atom, bond, lattice, supercell, transform and snapshot
  edits on a document with an explicit bond undo to the exact initial
  structure and redo to the final structure.
- Node entry and Web Worker contracts (Task 24.14.7): `js/node.js` now
  initializes the WASM module synchronously for Node and calls the real
  snake-case structure methods, round-tripping CIF, POSCAR and JSON files.
  `js/worker.js` exposes a testable `handle` envelope for supercell, slab,
  P1, PXRD and symmetry operations that matches the direct object API and
  reports malformed requests; `tests/node_worker.mjs` runs both contracts in
  `scripts/check-surfaces.sh`.
- Optimizer and scan validation (Task 24.7.4): a four-atom dihedral scan
  against the analytic torsion potential `0.5 (1 - cos(2 phi))` follows the
  curve within 0.05 degrees and 1e-4 eV with both L-BFGS and FIRE and finds
  the 0-degree minimum. Together with the existing LJ13/LJ38 ASE FIRE match
  and the 1 GPa `CellFreedom` stress check, the internal optimizer and scan
  validation is complete.
- MOF and molecular-crystal hydrogen strip-restore (Task 24.7.16):
  `add_hydrogens` infers common organic double, triple and aromatic bond
  orders from perceived bond lengths while explicit bonds keep their stored
  order. Prepared MOF-5, HKUST-1 and MOF-74 restore 24, 24 and 6 aromatic
  hydrogens within 0.1 A after H-only UFF relaxation, and RDKit benzene,
  naphthalene and 1,4-benzoquinone molecular crystals with explicit bond
  orders match counts and hydrogen positions directly within 0.1 A.
- Even-supercell force constants (Task 24.7.13): phonon folding now
  distributes each supercell Hessian block over every shortest periodic image
  under the supercell lattice, matching phonopy's shortest-vector convention.
  A 2x2x2 LJ argon reference matches phonopy at the interior (0.25, 0.25,
  0.25) point and at every other sampled q-point within 0.01 cm^-1; the
  3x3x3 dispersion, DOS, thermal and analytic-chain checks remain green.
- SMILES ring-closure chirality (Task 24.11.15): the parser converts source
  `@`/`@@` markers to canonical tetrahedral parity from the complete ligand
  order including implicit hydrogens and ring closures, and the writer emits
  markers from the actual depth-first neighbour permutation. The ChemBL
  1,000-molecule campaign now matches RDKit in 1000/1000 isomeric cases;
  compact chiral ring-closure cases are covered on Rust, CLI, Python and
  WASM.
- Resource guard and build hygiene (Task 24.0.11): every local build, test,
  bench and run goes through `scripts/resource-guard.sh`, which enforces an
  8 GiB cgroup memory ceiling with zero swap, leaves all CPUs available and
  verifies the limits before exec. The dev, test and bench profiles drop debug
  information and incremental state, the guard disables incremental
  compilation and `scripts/check-safety.sh` rejects `unsafe` outside the pyo3
  allow and explicit leak APIs. The Cargo runner re-enters the guard for
  prebuilt test and run binaries. Disk bandwidth is not throttled; the
  100 MB/s write cap was dropped on 2026-12-12.
- Interfaces against pymatgen and hand-built stacks (Task 24.6.6):
  `lattice_matches` now follows `ZSLGenerator` (area multiples, Hermite
  transformation matrices, reduced vectors, pymatgen default tolerances) and
  matches five square, rectangular, hexagonal and tilted cells at 1e-9
  relative. `stack_slabs` now preserves substrate geometry, maps the film
  through its fractional in-plane coordinates, and produces the exact gap,
  total cell height and fractional registry verified against hand-built
  references. Binding defaults use the ZSL tolerances and unbounded matrices.
- Miller indices against pymatgen (Task 24.6.1): `unique_miller_indices`
  now searches the holohedry of the unit-volume reciprocal lattice and uses
  pymatgen's candidate ordering and family test. The 35-material fixture
  matches exact hkl sets and d-spacings at 1e-9 A through index 3, fixing
  hexagonal and other non-cubic families (Mg drops from 57 to 29 classes);
  CLI, Python and WASM checks cover the hexagonal case.
- Adsorption sites against pymatgen (Task 24.6.10): `adsorption_sites` now
  follows `AdsorbateSiteFinder` with surface atoms within 0.9 A, a periodic
  5x5 Delaunay network, acute-triangle hollow filtering, near-duplicate and
  slab-symmetry reduction and the 2 A surface-normal offset. It matches the
  site kinds, counts and 1e-3 A positions on fcc(111)/(100), hcp(0001),
  bcc(110) and rutile(110); `site_layers > 1` keeps the covalent per-layer
  path.
- Physical slab layer clustering (Task 24.6.9): the default 0.1 A plane
  tolerance is clustered periodically across the cell boundary with circular
  means, so rounded CIF special positions no longer add spurious cuts. The
  termination fixture now covers 14 surfaces including ZnO (110) and quartz
  (100), matching pymatgen terminations, top-layer elements and cut shifts.
- LJ cluster optimization (Task 24.7.4/24.7.11): an in-test Lennard-Jones
  calculator and FIRE match ASE FIRE on the LJ13 and LJ38 energies and sorted
  pair distances at 1e-5, and L-BFGS never ends above the FIRE minimum. ASE
  BFGS finds a deeper LJ38 local minimum from the same start, a documented
  path difference. UFF silicon relaxed at 1 GPa holds the angles and
  `stress = -P I` to 5.3e-3 GPa; a variable cell with no free quantity is
  rejected.
- Vibrations and thermochemistry (Task 24.7.5): the LJ7 frequencies match
  ASE `Vibrations` to 0.0012 cm^-1 (tolerance 0.1) with six zero modes, and
  the harmonic and ideal-gas thermochemistry match ASE at 1e-6 relative
  (1e-5 for the entropy, limited by the CODATA 2018 Boltzmann constant).
  The phonopy force-constant and dispersion checks are tracked as 24.7.12.
- Hydrogen placement and preparation (Task 24.7.7/24.7.15): 15 RDKit
  molecules, including acetate, ethene and acetylene, keep exact hydrogen
  counts; the X-H bonds match within 0.0011 Angstrom and the benzene,
  pyridine and naphthalene hydrogen positions within 0.0030 Angstrom after
  a hydrogen-only UFF relaxation. The preparation pipeline matches its
  individual hydrogens, minimize, charges and vibrations steps exactly. The
  MOF strip-restore pass with explicit or length-inferred bond orders was
  completed in Task 24.7.16.
- Crystal graphs (Task 24.13.1): the cubic Si and NaCl edge sets, image
  offsets and distances match pymatgen `get_all_neighbors` at 1e-9 Angstrom.
  The non-cubic boundary-image reconciliation stays in Task 24.13.7.
- Datasets, splits and imports (Task 24.13.3): JSON Lines and dedup round
  trips are deterministic, Parquet is read by pyarrow 26.0.1 and pandas
  3.1.1 with the same rows, extxyz import matches ASE at 1e-9 Angstrom
  through the CLI and Python, and the cluster split keeps every group in one
  split. OPTIMADE partial occupancies are expanded into disorder groups and
  compared with pymatgen and ASE; the WASM import/split exports are covered.
- Adapter round trips (Tasks 24.12.4/24.12.6): all 71 valid corpus CIFs
  round-trip through ASE and pymatgen at 1e-9 Angstrom, including MIL-53
  deuterium and the partial-occupancy structures. Representative objects
  preserve charges, moments, tags, constraints and site properties; phonopy
  and RDKit preserve cell, positions, bonds and charges.
- Polymers (Task 24.11.4): polyethylene and polyacetylene reach the target
  density with a 3.5e-10 relative error; CCO records its 0.982 g/cm3
  widening. Composition is exact, no pair is closer than 1.34 Angstrom and
  RDKit sanitizes the extracted chains, including polyacetylene's alternating
  double bonds. The Rust, CLI, Python and WASM surfaces are covered; CCO at
  1.000 g/cm3 is documented as geometrically infeasible and widens to
  0.982 g/cm3.
- FF parity rows (Task 24.14.1): vibrations, thermochemistry, optimization
  and UFF typing are now marked validated against their existing analytic
  and UFF reference tests.
- Carbon builders on WASM (Task 24.11.3): the twist, ribbon, ZTC,
  schwarzite, C20, C60, graphene, nanotube and disordered-carbon info and
  CIF text exports are now covered by the WASM tests, raising the validated
  surface rows.
- ChemBL geometry campaign (Task 24.11.16): the full streaming ETKDG+MMFF
  comparison completes with 643 embedded, 343 skipped above 200 atoms, 5
  ETKDG failures and 9 other failures. No molecule meets the 0.05
  Angstrom/5 degree bounds; the median bond error is 0.202 Angstrom and the
  median angle error 35.5 degrees. The simple embedder is not an ETKDG
  replacement for large flexible molecules.
- OpenSMILES conformance (Task 24.11.13): 39 valid cases round-trip to the
  same RDKit isomeric SMILES and 7 invalid cases are rejected. The parser now
  applies `+n`/`-n` bracket charges correctly, rejects unclosed brackets and
  consecutive bond symbols. The full-set ETKDG+MMFF geometry check is tracked
  in Task 24.11.16.
- SMILES campaign (Tasks 24.11.8/24.11.9/24.11.10/24.11.11/24.11.12): the ChemBL
  1,000-molecule set parses 1000/1000, produces RDKit-parseable strings for
  all 1,000 and matches the heavy-atom graph in 1000/1000 cases. Isotope and
  stereo markers are preserved, the branch-order parity is corrected and
  `/`/`\` double-bond directions are retained, so the isomeric match reaches
  997/1,000. The remaining three ring-closure cases are in Task 24.11.15.
- IR/Raman selection rules (Task 24.10.9): a new `selection_rules` analysis
  projects each real mode onto the vector and symmetric rank-2
  representations using the point-group operations and atom permutations.
  Water, methane and SF6 match the group-theory counts, including the
  centrosymmetric mutual-exclusion rule. Rust, CLI, Python and WASM expose
  the analysis; phonopy-spectroscopy intensities remain in Task 24.10.10.
- IR, Born-charge IR and Raman spectra (Task 24.10.5): the Rust and CLI
  surfaces produce the expected water modes with positive intensities and
  activities; the Raman powder average matches the closed form. The
  selection-rule engine remains open in Task 24.10.9.
- ZTC and schwarzite distributions (Task 24.11.3): the gyroid and Schwarz P
  carbon networks match the recorded RDF and coordination goldens in the
  Rust, CLI and Python surfaces. The Crystal-Builder reference distributions
  are tracked as Task 24.11.9 because they are not available here.
- Twists, ribbons and disordered carbon (Task 24.11.3): commensurate twists
  match the analytic angle, atom-count and three-fold coordination formulas;
  ribbons match the analytic cell and 2 * width * length atom count; the dia
  disordered-carbon recipe matches the Crystal-Builder golden density, edge
  chemistry and ring census. The Rust, CLI and Python twist/ribbon surfaces
  are covered.
- C20 and C60 fullerenes (Task 24.11.3): both are generated from their
  icosahedral constructions with exact Ih symmetry. C20 has 30 bonds at
  1.450 Angstrom and 12 pentagons; C60 has 30 6:6 bonds at 1.401 Angstrom,
  60 5:6 bonds at 1.458 Angstrom, 12 pentagons and 20 hexagons. The Rust,
  CLI and Python surfaces are covered.
- Carbon builders (Task 24.11.3): all 230 `(n,m)` nanotubes up to `(20,20)`
  match ASE 3.29.0 at 4.7e-11 Angstrom maximum position error, with exact
  atom counts, diameters and chiral angles; four graphene supercells match
  the ASE lattice and bond length. The Rust and CLI surfaces are covered.
- Fragment library and guests (Task 24.11.2): SMILES attachment points
  `*`/`[*:n]` now parse as the dummy species `X`, so all 49 fragments embed.
  RDKit sanitizes every entry with exact atom and bond counts, substitution
  keeps the cell and composition, and guest placement enforces the clearance
  threshold in the Rust, CLI, Python and WASM surfaces.
- Embedded molecule geometry (Task 24.11.8): 11 molecules embedded through
  the CLI match RDKit ETKDG+MMFF at 0.049 Angstrom for the bond lengths and
  4.03 degrees for the angles. Carboxylates, benzoic acid, propyne and CO2
  exceed the 0.05 A/5 degree bound and stay open with the full campaign.
- SMILES graph validation (Task 24.11.1/24.11.8): 22 RDKit molecules,
  including aromatic, charged, branched and ring-closure cases, parse with
  exact atom and bond graphs, and all 22 round-trip through the sketch
  writer. The writer now emits lower-case aromatic atoms and places branches
  on the parent atom; the full 1,000-molecule campaign and the embedded
  geometry are tracked as Task 24.11.8.
- Magnetic form factors (Task 24.10.4): the International Tables C 4.4.5
  `<j0>`/`<j2>` coefficients for 70 ions are embedded and exposed through
  the new ion functions; 19 ions match the published table exactly in the
  coefficients and at 2.2e-16 relative on a `sin(theta)/lambda` grid.
- Electron diffraction (Task 24.10.2/24.10.8): Cu [001]/[011],
  Si [001]/[110] and NaCl [001] at 200 kV match pymatgen's `TEMCalculator`
  spot positions at 5.0e-5 1/Angstrom. The Peng, Ren, Dudarev and Whelan
  (1996) four-Gaussian electron table is embedded as
  `crates/xtalforge-analysis/data/peng_electron.json`, so the normalized
  kinematic intensities match at 2.5e-15 relative.
- Neutron powder diffraction (Task 24.10.1): NaCl, Si, CaF2 and LiH match
  pymatgen's `NDCalculator` at 1.5406 Angstrom, with reflection positions
  exact to 7.1e-14 degrees and Lorentz-corrected normalized intensities to
  1.5e-15 relative. The GSAS-II cross-check is tracked as Task 24.10.7.
- LJ transport and equation of state (Task 24.7.14): a 100 ps Langevin
  trajectory reproduces ASE's liquid-argon RDF within 0.133 and the
  diffusion coefficient within 3.0 %. The Johnson, Zollweg and Gubbins
  (1993) MBWR equation of state matches an independent implementation on 25
  state points at 3.3e-11 relative and locates the critical point at
  rho* 0.3100, T* 1.3130 and P* 0.12994.
- Molecular dynamics validation (Task 24.7.6): the periodic LJ argon NVE
  trajectory matches ASE 3.29.0 at 4.3e-11 Angstrom over 50 steps, the 10 ps
  energy drift is 4.7e-5 eV, the Langevin and Nose-Hoover kinetic mean and
  variance stay within 1.3 standard errors of the canonical values, and the
  NPT mean pressure tracks 0, 0.5 and 1 GPa within 0.04 GPa. The RDF,
  diffusion and Johnson EOS comparison are tracked as Task 24.7.14.
- Neutron-weighted phonon DOS (Task 24.10.5): the LJ argon 4x4x4 DOS
  matches phonopy at 4.2e-6 absolute, and the mode weights remain covered by
  the closed-form test. The IR/Raman selection rules and the
  phonopy-spectroscopy intensities are tracked as Task 24.10.9.
- Phonopy dispersion and thermal properties (Task 24.7.12): an fcc LJ argon
  crystal matches phonopy 4.14.0 at 2.6e-3 cm^-1 along Gamma, an interior
  point, L and X, the Gamma acoustic modes stay below 1e-3 cm^-1, the
  analytic 1D chain matches `sqrt(4k/m) sin(pi q)` at 7.5e-12 cm^-1, and
  the 4x4x4 mesh free energy and entropy match at 1.6e-6 and 1e-5 relative.
  The even-supercell boundary-image distribution was completed in Task 24.7.13.
- Crystal-graph validation (Task 24.13.1): cubic Si and NaCl edge sets,
  image offsets and distances match pymatgen at 1e-9 Angstrom. Non-cubic
  boundary images are tracked as Task 24.13.7.
- Elastic derived moduli (Task 24.7.3): `ElasticTensor::from_stiffness` and
  the Voigt/Reuss/Hill bulk and shear moduli, Young modulus and Poisson ratio
  match pymatgen at 1e-9 relative on cubic, hexagonal and triclinic C_ij.
  The LJ/LAMMPS/L3 checks are tracked as Task 24.7.10.
- Ewald against pymatgen (Task 24.7.2): NaCl, CsCl, ZnS, CaF2, ZnO and
  MgO match `EwaldSummation` at 1e-7 relative. The QEq/EQeq/EEQ charge
  comparison is tracked as Task 24.7.9.
- Interstitial validation and symmetry clustering (Tasks 23.2.10/24.6.11/
  24.6.12): Voronoi vertices are coalesced, clearance-filtered, single-linkage
  clustered with periodic averaging and grouped with the pymatgen
  `StructureMatcher` tolerances (unimodular lattice mappings, Hungarian site
  assignment, normalized site tolerance) while caching exact host symmetry
  orbits. Rutile and quartz now match the pymatgen-analysis-defects distinct
  sites, and `validation_interstitials.rs` matches all eight catalogue
  materials in count and symmetry-equivalent position at 1e-2 Angstrom. The
  fixture (Task 24.6.11) originally covered six materials; the matrix remains
  at 887 done and 29 pending rows.
- Point-defect orbit validation (Task 24.6.3): vacancy and substitution
  counts match the pymatgen/spglib orbits on all 35 catalogue materials,
  including per-element counts, and the eight-material interstitial
  comparison closes Task 24.6.3.
- Wulff shape validation (Task 24.6.2): the construction now places faces
  at the unit normal, matching pymatgen volume, area, shape factor,
  anisotropy and energy-resolved fractions on cube and tetragonal sets.
  Adsorption sites are tracked as Task 24.6.10.
- Slab terminations against pymatgen (Task 24.6.8): 11 surfaces across
  cubic, tetragonal, hexagonal and trigonal cells match the termination count
  and top-layer elements. ZnO (110) and quartz (100) are tracked as 24.6.9.
- Miller indices on non-cubic cells (Task 24.6.1): the reciprocal family
  now uses the transpose of the direct-space rotation, so hexagonal and
  trigonal sets match pymatgen (29 instead of the old 57). Slab terminations
  are tracked as Task 24.6.8.
- Powder demo page (Task 24.5.9): `docs/demos/powder.md` walks peak
  finding, indexing, Le Bail, Pawley and Rietveld through the WASM panel,
  documents the five CLI commands and is covered by the Playwright battery.
- Automatic pipeline validation (Task 24.5.8): the full peaks/index/
  leading-cell/Le Bail/Pawley/Rietveld run recovers the tetragonal TiO2 cell.
  Cubic/hexagonal family ranking and the 200-seed calibration are tracked as
  Task 24.5.16.
- Rietveld synthetic-truth validation (Task 24.5.7): a 1 % wrong cell and
  ADP are refined to within 3 esd, scale and background to 1e-6, and a
  displaced coordinate to within 3 esd at Rwp below 0.05. GSAS-II and the
  measured CPD/NIST benchmarks are tracked as Task 24.5.15.
- Le Bail and Pawley validation (Task 24.5.6): a noisy CsCl pattern with
  a zero shift recovers the cell and zero within 3 esd, and every extracted
  intensity within 3 combined esd at Rwp below 0.05. GSAS-II cross-checks are
  tracked as Task 24.5.14.
- Powder indexing validation (Task 24.5.5): exact calculated patterns for
  Si, rutile and ZnO recover the Niggli cell, and the cubic and general
  engines agree to 1e-3. Orthorhombic/monoclinic and perturbation robustness
  are tracked as Task 24.5.13.
- Extinction classes against cctbx (Task 24.5.4): the -4..4 systematic
  absence partition matches for all 228 groups in the five metric families;
  the two triclinic groups remain covered by the per-setting absence test.
- Instrument L1 validation (Task 24.5.3): Caglioti FWHM and the
  Lorentz-polarization factors match their analytic laws at 1e-12, and the
  seven presets are checked against their documented coefficients. GSAS-II
  point-by-point profiles are tracked as Task 24.5.12.
- Anisotropic U convention (Tasks 24.5.2/24.5.11): the CIF `U_ij` is converted
  with the reciprocal cell lengths (`a*, b*, c*`), projected onto the parent
  site-symmetry group and rotated (`R U* R^T`) to every P1 image, matching
  cctbx. `Structure::as_p1` stores the projected and rotated tensor on
  each P1 site; PXRD, Rietveld, neutron, electron and single-crystal structure
  factors share the corrected path. `validation_anisotropic_convention.rs`
  freezes the hexagonal reciprocal-length expression, image rotation and
  site-symmetry projection at 1e-12 relative. The earlier unchanged-tensor
  convention and the claim that Al2O3/calcite were external-data deviations
  are superseded.
- Single-crystal structure factors (Task 24.5.2):
  `tests/reference/diffraction/structure_factors.json` now covers Si, NaCl,
  CaF2, quartz, calcite and Al2O3 with cctbx 2025.11 IT92 structure factors;
  `validation_structure_factors.rs` matches 912 reflections at worst 7.83e-7
  relative amplitude and 1.96e-6 degree phase. `hkl_text` now writes true
  SHELX HKLF 4 fixed columns `3I4,2F8.2` with the `0 0 0 0.00 0.00`
  terminator (the old space-separated 14.6 columns were misparsed by cctbx);
  the cctbx `iotbx.shelx.hklf` reader recovers exact indices and intensities
  within 0.005 (1e-4 relative for I >= 50). The end-to-end PXRD reference was
  updated to the same convention.
- Rhombohedral/trigonal PXRD multiplicity (Task 24.5.10): the engine's
  `h @ R^-1` reciprocal orbit is correct; cctbx and spglib confirm 6 for
  Al2O3 `(1,0,-2)`, while pymatgen's four-index conversion doubles it to 12.
  The multi-radiation fixture now takes multiplicities from cctbx and includes
  Al2O3 and quartz again.
- Multi-radiation PXRD validation (Task 24.5.1): Si, NaCl and CaF2 match
  pymatgen at Cu Kα, Cu Kα1, Mo Kα, Co Kα, Cr Kα and a 0.5 Å synchrotron
  wavelength at 1e-4° with exact multiplicities; the rhombohedral/trigonal
  multiplicity discrepancy is recorded under Task 24.5.10.
- EOS and convex-hull validation (Task 24.6.7): the Birch-Murnaghan,
  Vinet and Murnaghan fits match pymatgen and ASE to 1e-5 relative, and the
  pymatgen `PhaseDiagram` hull distances and decompositions match to
  1e-9 eV/atom.
- CIF read and P1 validation (Task 24.2.3): all 52 readable corpus and
  catalogue CIFs match the gemmi-expanded sites at 5e-4 A (special-position
  rounding), pymatgen density at 1e-3 relative, and the full-cell formula,
  labels and occupancies exactly.
- Element table validation (Task 24.2.1): the IT92 X-ray form factors of all
  98 embedded elements match cctbx on 21 `sinθ/λ` points to 1e-4 relative,
  the 75 neutron scattering lengths match the NIST/News 1992 table to 1e-9 fm,
  and the derived constants match CODATA 2018 at 1e-12 relative.
- Generated validation report (Task 24.15.1): `scripts/reference/report.py`
  joins the 912-row matrix with the measurement log and
  `scripts/validate.sh` refreshes `docs/guide/validation-report.md`, which
  shows the oracle, cases, worst measured error, tolerance and margin for
  every capability and marks unmeasured rows as pending.
- Phase 24 validation harness (Tasks 24.0.1-24.0.7): the pinned reference
  environment and `check-env.sh`, the JSON Schema and provenance loader with
  input SHA-256 verification, testkit comparators for periodic structures,
  patterns, block statistics, graphs and sets plus the measurement recorder,
  `scripts/validate.sh` (`unit`/`ci`/`full`/`campaign`), the campaign drivers
  with real CoRE MOF/QMOF/tmQM checksums, the assertion-strength lint with its
  baseline, and the 907-row validation matrix generated from the real CLI,
  Python, WASM and parity exports.
- Committed reference fixtures for cell geometry against gemmi, ASE and
  pymatgen; spglib datasets for the corpus; PXRD against pymatgen; the
  element table against mendeleev; CIF read/P1; ASE neighbors; pymatgen
  supercells; 35 catalogue materials with 294 setting/perturbation variants;
  345 Hall settings; 14 molecules; and the 17-CIF campaign summary with its
  schema test.
- Additional L1/L2 validation: Ewald against the analytic NaCl/CsCl/zinc
  blende Madelung constants, UFF forces against central finite differences,
  the full 530-setting spglib Hall catalogue, and molecular point groups
  against pymatgen.
- The missing parity rows for `ff_energy`, `ff_optimize`, `ff_charges`,
  `ff_vibrations`, `ff_thermo`, `ff_types`, `ff_ir`, `ff_ir_born`, `render`,
  `script`, `trajectory` and `spacegroup`.
- RDF, fingerprint and ML-descriptor validation (Task 24.4.5): the ASE bin
  edge and shell-volume conventions now match `get_rdf` at 1e-9, self-image
  pairs count once, and fingerprints use volume per atom so all 66 cell
  variants reach 0.999 similarity while polymorphs stay separated.
- Deformation, rattle, interpolation and edit-command validation (Task
  24.4.6): the analytic deformation gradient and volume/density targets are
  exact to 1e-12, the rattle amplitude is the RMS displacement and its radial
  distribution is checked against the half-normal CDF over 10,648 atoms,
  interpolation matches pymatgen on a triclinic cell, and the scripted
  move/set-element lists undo and redo exactly. The run uses the resource
  guard described under Task 24.0.11.
- Bond-valence sums on all 35 catalogue materials and site-resolved
  oxidation states on the 24 materials pymatgen can assign (Task 24.4.3),
  including the Fe3O4 eight Fe2+/sixteen Fe3+ split and the 8/3 average.
- Ordinary and radical Voronoi cells validated against Voro++ 0.4.5 on the
  35-material catalogue (Task 24.4.2), with `radical_voronoi` exposed on the
  Rust, CLI (`features voronoi --radii`), Python and WASM surfaces. Face
  matching now uses the plane normal and offset, so tiny faces are assigned
  to the correct neighbor; the Voro++ text output sets the 1e-3 A^2 face-area
  tolerance.
- Structure matching, equality classes, periodic RMSD and Kabsch alignment
  against pymatgen `StructureMatcher`, scipy and RDKit on 96 pairs with the
  catalogue variants, polymorphs, alloy decorations and near-duplicates
  (Task 24.4.1), exposed through the CLI, Python and WASM tests. The matcher
  now standardizes with `symprec = stol` and refines the origin translation;
  the pymatgen volume-normalized RMS is compared at 1e-4 A and the Kabsch
  coordinates at 1e-10.

### Changed

- `serde_json` enables the `float_roundtrip` feature so parsing a serialized
  floating-point field preserves its last bit; this keeps exact equality and
  `--check` comparisons meaningful for the new Monte-Carlo porosity fields.

- The new `mc_*` fields on `PorosityReport` and `PoreDescriptors` are
  additive on the CLI, Python and WASM JSON outputs; Rust struct literals
  must include them (same convention as the earlier `di`/`df`/`dif` fields).

- Validation matrix and rustdoc hygiene: the five `Structure` handle exports
  added with the playground object API (`ff_charges`, `mof_check_json`,
  `porosity`, `voronoi_json` and `wyckoff_assignments`) now have matrix rows,
  WASM tests in `phase11.rs`, and the regenerated 924-row matrix/report; the
  two broken intra-doc links in `lebail/profile.rs` and `pawley/profile.rs`
  point at `super::le_bail` / `super::pawley_refine`, so
  `RUSTDOCFLAGS="-D warnings" cargo doc --workspace --no-deps` passes.

- Repository hygiene: the five source and test files that exceeded the
  500-line rule were split or compacted (polyhedron face helpers, the matcher
  Hungarian solver, the Python package entry point and the Phase 1 Python and
  CLI test modules), and the stale carbon atomic-mass assertion in the scalar
  tests now uses the current 12.011 value. `scripts/check-rules.sh` passes.

- Python batch GIL release (Task 23.3.2): `xtalforge.batch.read`,
  `detect_symmetry` and `pxrd` accept `threads=` and run items concurrently
  through a bounded thread pool while preserving input order. The underlying
  `read`, `detect_symmetry` and `pxrd` bindings release the GIL with
  `py.detach`; tests compare 1 and 4 threads byte for byte and verify the
  order of mixed inputs.

- Elastic tensor completeness (Tasks 23.2.7/24.7.3): `elastic_tensor_with_options`
  adds symmetry-reduced strain probes for cubic, hexagonal and tetragonal
  crystals, relaxed-ion L-BFGS relaxation per strained cell, the universal
  anisotropy index and Born stability criteria per lattice system. The
  legacy `elastic_tensor` stays clamped-ion; the CLI (`--relax-ions`,
  `--no-symmetry-reduce`), Python keyword arguments and the WASM optional
  options JSON expose the new controls. `elastic_completeness.rs` checks the
  analytic Lennard-Jones fcc C11, C12, C44 and Cauchy relation at 1e-6,
  reduced-vs-full tensors for Si, Mg and rutile, and the new reports.

- Multicomponent multi-sublattice SQS (Tasks 19.2.3/23.2.9): `multicomponent_sqs`
  accepts any number of disorder groups and split positions, keeps each
  sublattice's species counts and exposes pair, triplet and quadruplet shells
  through Rust, CLI `features sqs --multicomponent`, Python
  `multicomponent_sqs` and WASM `multicomponent_sqs`. The legacy
  single-sublattice and binary paths are unchanged; `cluster_expansion_sqs.rs`,
  `test_features.py` and the WASM phase 9 tests cover two-sublattice and split
  position cases deterministically. After registering the object-handle
  exports below the matrix records 924 capabilities, all 924 done.

### Breaking

- `MagneticDataset` gained the `bns_number` field; Rust struct literals must
  set it. The Python, WASM and CLI JSON outputs only gained a field.
- `StructureFingerprint` gained the `volume_per_atom` field; Rust struct
  literals must set it. The similarity now uses that invariant volume instead
  of the raw input cell parameters.
- `OxidationReport` gained the `average_by_element` field and its site states
  are now resolved per symmetry orbit instead of once per element; Rust
  struct literals must set the new field, while the bindings only gained a
  field and the Fe3O4 Fe2+/Fe3+ split.

### Deprecated

- UFF parameter aliases `x1`, `d1` and `z1` (use `vdw_radius`,
  `vdw_energy` and `effective_charge`); Python `interpolate_structures`
  (use `interpolate`); WASM `supercell_info` (use `Structure.supercell`);
  CLI `symmetry detect --angle-tol` (use `--angle-tolerance`). The full
  1.15.0 inventory is `docs/api/deprecations.json`, checked by
  `scripts/check-deprecations.sh` and frozen by
  `crates/xtalforge/tests/deprecations.rs`.

- CIF/POSCAR/XYZ writer round trips on six corpus materials (Task 24.2.4),
  with the matrix row marked done.
- Cell and reciprocal geometry validated against gemmi, ASE and pymatgen on
  55 CIFs and 10,000 generated cells, plus the 7^3 minimum-image brute force
  (Task 24.2.2), with the row marked done.
- Supercell matrices validated against pymatgen and ASE, and 19 optimal
  supercells against ASE's length score across five crystal systems
  (Task 24.2.5), with the row marked done.
- Runtime deprecation assertions on the CLI, Python and WASM surfaces,
  covering the deprecated name, the replacement and the once-per-process/page
  rule (Task 23.4.2).
- Distance, angle and torsion validated against ASE and RDKit on seven
  molecule fixtures, and the neighbour pairs against ASE and matscipy at 3, 5
  and 8 A (Task 24.2.7).
- Limit boundaries, byte-identical project/workspace archives and
  jsonschema-valid parameter schemas (Task 24.2.9).
- Slab geometry on 35 faces against ASE and pymatgen, with the vacuum and
  bond-cut conventions recorded as documented deviations (Task 24.2.6).
- Bond, ring, ring-path and functional-group validation with Open Babel,
  pymatgen, RDKit and IZA channel sizes, with the missing R.I.N.G.S./CHA and
  pymatgen metal-bond data recorded as explicit exceptions (Task 24.2.8).
- Scene counts and bounds against the P1 cell, trimesh mesh round trips and
  committed SVG/PNG render goldens, with the Khronos validator and composite
  watertightness recorded as explicit exceptions (Task 24.2.10).
- Full spglib datasets at 1e-5, 1e-3, 1e-2 and 1e-1 A, 294 setting variants,
  645 Hall cases and the Python `get_symmetry_dataset` adapter, with the
  standardized-cell axis/origin tie recorded as an explicit exception
  (Task 24.3.1). The dataset now exposes `choice` and `point_group`.
- Conventional and primitive standardization on 35 materials and 645 Hall
  cases, plus Niggli/Delaunay/Minkowski reduction on 10,000 seeded skewed
  cells, with cctbx and Minkowski-basis uniqueness recorded as exceptions
  (Task 24.3.2).
- Wyckoff assignments against spglib and cctbx, asymmetric-unit round trips
  for the catalogue and all Hall cases, and representative change-of-setting
  checks (Task 24.3.3), with origin-choice letter aliases recorded.
- Maximal t-subgroups against the cctbx subgroup graph, maximal t/k subgroup
  indices and counts against GAP/Cryst for all 230 groups, subgroup lowering
  on strained CsCl cells, and spglib-matched tolerance ladders and
  diagnostics (Task 24.3.4), with the arbitrary-embedding lowering limitation
  recorded.
- Space-group catalogue against spglib and cctbx for all 530 Hall settings,
  with exact Wyckoff multiplicity/site-symmetry order and a probe-grid
  systematic-absence signature, exposed through the CLI/Python/WASM
  `spacegroup` browser (Task 24.3.8).
- Layer groups against pyxtal 1.1.5 on all 80 groups, generated two-element
  layers and graphene/h-BN/MoS2, plus the C60 `Ih` molecular point group
  (Task 24.3.7). Three layer origin aliases are recorded.
- Magnetic space groups against spglib/MAGNDATA on 46 commensurate entries and
  four synthetic non-collinear cells, plus mCIF round trips and magnetic
  asymmetric-unit expansion (Task 24.3.5). `MagneticDataset` carries the BNS
  number, non-collinear moments get the Cartesian axial-vector action, and
  duplicate mCIF labels are matched by site index.
- Brillouin-zone volumes and counts for all 14 Bravais variants against SciPy
  and band paths against pymatgen/seekpath (Task 24.3.6). The hR points are
  now computed from the rhombohedral angle, digit-suffixed path labels are
  parsed correctly, and `oS` maps to `oC`; the aP/mC/mP/tI fixed-table
  deviation is documented.
- `change_setting` now uses a 1e-3 A internal tolerance so origin and
  cell-choice changes on standardized cells identify the target group.
- DScribe descriptor campaign (Task 24.13.2): the streaming comparison covers
  the test corpus and the 18 CoRE MOFs with SOAP (68 periodic structures,
  5e-4), ACSF (67, 5e-6) and MBTR (54 compact clusters, 5e-6). One malformed
  CIF, 11 structures above 1000 atoms and 10 disordered/partially occupied
  structures are recorded as skips. Rotation, atom permutation and a 2x1x1
  supercell leave the SOAP/ACSF environments unchanged; MBTR is invariant
  under rotation and permutation. The fixture is
  `tests/reference/materials/descriptors_dscribe.json`.
- ML inference and active learning (Task 24.13.4): ONNX predictions match
  onnxruntime 1.32.0 on four feature vectors and the Cartesian energy at
  1e-6; the linear predictor matches a NumPy reference at 1e-12; and
  `ml_select` reproduces the NumPy uncertainty, farthest-point and diversity
  selections exactly. The active-learning workflow now emits seed zero in
  the random-search step, so the document is reproducible.
- Workflow YAML and resume validation (Task 24.13.5): 31 supported official
  yaml-test-suite cases match their JSON expectations and the 375 remaining
  cases are listed as skipped with a reason. `jsonschema` 4.26.0 validates
  the JSON/YAML fixtures, the active-learning workflow and the search
  workflow; interrupted and resumed runs write byte-identical outputs to an
  uninterrupted run.
- Cross-surface measures (Task 24.14.1): the CLI, Python and WASM
  `distance`, `angle`, `torsion` and `neighbors` rows are now backed by the
  surface tests, with the Python torsion and neighbour distances pinned to
  the ASE/RDKit-validated values. The `version`/`element`, cell/lattice and
  supercell/optimal-supercell rows are backed by the shared-vector and
  catalogue tests, raising the validated count by 21. The read/info,
  `convert`, `trajectory` and `write` rows add 23 more, including the
  project, MOF-database and P1 text surfaces. The `coordination` rows add
  four more with CrystalNN NaCl 6 and Si 4. The PXRD (`pxrd`, `pxrd_info`)
  and Python/WASM `unique_miller_indices` rows add six more, backed by the
  cctbx/pymatgen fixtures. The `powder_index`, `powder_lebail` and
  `powder_pawley` Python/WASM rows add six more with the powder goldens and
  the synthetic CsCl patterns. The `wulff` and `adsorption_sites` CLI,
  Python and WASM rows add six more, backed by the pymatgen-validated cube
  and the two-layer slab fixtures. The `neutron_powder` and
  `electron_diffraction` Python/WASM rows add four more, backed by the NaCl
  patterns. The `eos_fit` and `convex_hull` Python/WASM rows add four more,
  backed by the pymatgen/ASE EOS and hull fixtures. The porosity, Zeo++
  channel and MOF pore rows add nine more, backed by the Zeo++ reference
  tables and the platform fixtures. The hydrogen placement and preparation
  rows add seven more, backed by the methane and Si surface tests. The
  `special_quasirandom` rows add three more with the pair/triplet
  correlations and the deterministic Zn/O assignment. The
  `mof_ml_features` rows add three more with the 12-feature RAC fixture.
- The shared element vectors use the CIAAW H = 1.008 and C = 12.011 masses,
  and the NaCl density expectation follows Cl = 35.45, so the stale
  hello-world vectors match the current element table.
- Provenance validation (Task 24.13.6): `Provenance::sha256` hashes the
  deterministic canonical JSON, a fixed record digests to
  `b0236921d96037747f1f987d48d615e56413c40a36b19bf4aa005406db1e7622` in Rust
  and Python, and the CIF, extxyz, project and structure-JSON writers
  round-trip the exact record text and digest. The CLI and Python extraction
  paths are covered by new tests.

### Added

- Phase 23 magnetic closures (Tasks 23.2.11/23.2.12): the magnetic
  asymmetric-unit expansion and the 70-ion International Tables C 4.4.5
  form factors are recorded as complete, backed by the 50-case MAGNDATA
  expansion test and the 19-ion coefficient/grid validation.
- Magnetic-ordering rows (Task 24.10.6): the CLI, Rust, Python and WASM rows
  are backed by the ordering and phase 19 tests. The matrix now records 887
  done and 29 pending.
- MOF net/database/pore and remaining surface rows: the Rust, Python, WASM
  and CLI rows for `mof_data`, interpenetration, net invariants/contraction,
  database read/screen/deduplicate, descriptors, `zeo_parse`,
  slab terminations, `generate molecule`, engine inputs/outputs/electronic/
  jobs, magnetic powder, automatic runs and elastic tensors are backed by
  their tests. The WASM `zeo_parse_info` export now includes
  `pore_limiting_diameter`. The matrix now records 883 done and 33 pending.
- MOF builder rows (Task 24.8.6): the Rust, Python, WASM and CLI
  `build_mof`, `mof_functionalize`, `mof_stack_layers`, `mof_mixed`,
  `mof_defects`, `functionalization_sweep` and `mof_dataset` rows are backed
  by the builder tests. The matrix now records 850 done and 66 pending.
- MOF checker, identity and adsorption rows (Tasks 24.8.2/24.8.3/24.8.4/
  24.9.2/24.9.3/24.9.4): the Rust, Python and WASM rows for checking, open
  metal sites, deconstruction/MOFid, Widom, GCMC and RASPA are backed by the
  platform tests. The matrix now records 829 done and 87 pending.
- MOF cleaning rows (Task 24.8.1): the Rust, Python and WASM
  `mof_solvent_remove`, `mof_disorder` and `mof_charge_balance` rows are
  backed by the platform tests. The matrix now records 808 done and 108
  pending.

### Fixed

- Oxidation-state estimation now falls back to the best penalised charged
  assignment when no neutral combination exists, as documented, fixing the
  pre-existing `database_reader_and_screening_are_deterministic` MOF test.
- MOF energy-grid, guest and force-field rows (Task 24.9.5): the Rust,
  Python and WASM rows are backed by the platform tests. The matrix now
  records 799 done and 117 pending.
- Point-defect surface rows (Task 24.6.3): the CLI, Python and WASM
  `vacancies`, `substitutions` and `interstitials` rows are backed by their
  tests. The matrix now records 790 done and 126 pending.
- Ordering and derivative rows (Task 24.6.4): the Rust, Python, WASM and CLI
  `orderings`, `derivative_structures` and `disorder` rows are backed by their
  tests. The matrix now records 781 done and 135 pending.
- Crystal and search generator rows (Tasks 24.11.5/24.11.6): the Rust,
  Python and WASM `generate_crystal`, layer/molecule/rod, `random_search`,
  `evolutionary_search` and `search_workflow` rows are backed by their
  tests. The matrix now records 772 done and 144 pending.
- Prototype and substitution rows (Task 24.11.7): the Rust, Python and WASM
  library, identification and substitution candidates are backed by their
  tests. The matrix now records 751 done and 165 pending.
- Structure matcher robustness (Tasks 23.2.10/24.6.12): the matcher now
  searches all lattice automorphisms for unit-determinant mappings and uses a
  optimal Hungarian assignment, so structures related by a symmetry
  operation with a new basis match. The regression test covers symmetry-
  related Si+H interstitials. Quartz pseudo-symmetry grouping remains open.
- Interface rows (Task 24.6.6): the Rust, Python and WASM `lattice_matches`
  and `stack_slabs` contracts are backed by their tests, and Python now
  exports `stack_slabs` from the package namespace. The matrix now records
  742 done and 174 pending.
- Additional surface rows: the CLI force-field energy/types/charges and
  engine-script rows, the Python engine-script, molecule/SMILES and graphene/
  nanotube builders, and the WASM molecule/sketch rows are backed by their
  existing tests. The matrix now records 736 done and 180 pending.
- Angle-tolerance units (Task 23.2.13): `SymmetryOptions` gains the canonical
  `angle_tolerance_degrees` field while keeping the legacy radians field for
  source compatibility. Python and the CLI use degrees, and the WASM
  `detect_symmetry`/`Structure.detect_symmetry` exports accept an optional
  degrees argument. Rust, Python, CLI and WASM tests cover the unit and alias
  paths.
- Error taxonomy rows (Task 24.14.5): the Rust, Python and WASM
  `error_category` contracts are backed by the limits, usability and phase 11
  tests. The matrix now records 724 done and 192 pending.
- Binding and packaging contracts (Task 24.14.7): ten L0 rows
  (`batch_api`, `structure_handle`, `structure_from_arrays`, `typed_arrays`,
  `typed_results`, `python_plugins`, `report_renderers`, `set_threads`,
  `models` and `ml_backends`) are backed by their surface tests. The matrix
  now records 724 done and 192 pending.
- Cross-surface validation (Task 24.14.1): the Python and WASM force-field
  rows, the Born/Raman tensor averages, the typed Python classes and error
  taxonomy, the workspace/project rows, the ASE/pymatgen/RDKit/phonopy
  adapters, mesh exports, engine presets/parsers, fingerprint similarity, the
  legacy interpolation row and the CLI force-field, engine, MOF, build, mesh,
  project, powder, feature, symmetry and space-group rows are backed by
  deterministic surface tests. The WASM agent, document, project/workspace,
  symmetry, MOF catalogue, ONNX/Parquet, buffer and powder rows are likewise
  backed. The typed `P1Cell`, `PxrdPattern`, `PorosityReport` and
  `OptimizeResult` wrappers, the analysis electron/neutron, derivative,
  substitution and project pack/extract CLI rows are also covered. The WASM
  prototype/functionalization, powder-cell, disorder, primitive/reduce CIF,
  mesh text, carbon recipe and preparation rows are backed by new WASM tests.
  The Python prototype, crystal-range, MOF-catalogue, ONNX-energy,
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
  lattice-match, edit, adsorption, sqs, hull and elastic rows are backed by the
  feature validation test. The CLI net-analysis and overlay rows are backed by
  the phase 3 analysis test. The Python agent session, DOS, document,
  build-document, cart, jsonable and interop rows and the WASM in-memory
  workflow row are backed by the new agent, engine and workflow tests. The CLI
  ML graph/SOAP/ACSF/MBTR/MOF-feature, active-workflow, import, split and
  Parquet rows are backed by the ML command test. The CLI stack, search,
  evolve, Le Bail and agent-script rows are backed by the feature, generation,
  powder and agent tests. The CLI ONNX energy/prediction, dataset prediction
  and batch-selection rows are backed by the ML test. The Python dataset
  prediction row is backed by the ML validation test. The CLI MCP/skill, Rust
  agent capabilities/verbs/run and Python/WASM agent rows are backed by the
  agent, MCP and skill tests. The CLI capabilities, completions, man, formats,
  modules and model rows and the Rust/Python/WASM deprecation, set-threads and
  ML-backend rows are backed by the CLI, docs, freeze, deprecation and
  usability tests. The matrix now records 711 done and 205 pending.
- Exact CrystalNN strategy (Tasks 23.2.8/24.4.4): `CrystalNnExact` adds
  exact spherical-polygon Voronoi solid angles, the pymatgen porous and
  electronegativity weights, covalent-radius distance cutoffs, semicircle CN
  bins and pymatgen's per-atom cutoff growth, while the previous approximation
  stays available. The new `voronoi_exact` strategy exposes the exact faces.
  The six L3 materials and all 48 measured catalogue/CoRE structures match
  the pymatgen neighbour sets and coordination numbers; four AVIPAX sites
  retain a 0.002 rounded-weight difference and the degenerate hBN CIF is
  skipped, both documented.

### Fixed

- Crystal-graph self-images (Task 24.13.7): the graph added a reverse edge
  for every periodic self-image, duplicating 54 edges on quartz. The reverse
  direction is now emitted only for distinct atom pairs, matching pymatgen;
  Si, NaCl, rutile, ZnO and quartz have identical edge sets, images and
  distances within 1e-9 Angstrom.
- The `zeo_radii` doc comment now links to `Error::InvalidInput` instead of
  the nonexistent `Error::Data`, so the rustdoc gate is green.
- Repository rule 1 (Task 24.15.2): split the five remaining over-500-line
  files — the Python binding root and package init, the Phase 1 surface
  tests, the magnetic-diffraction module and the CLI force-field commands —
  into focused modules. `scripts/check-rules.sh` now exits zero.
- Parity checker (Task 24.14.1): `ff_selection_rules` maps to the CLI `ff`
  family and the WASM `ff_selection_rules_info` export, and the WASM
  `symmetry` tier now enables `xtalforge/analysis` for `spacegroup_info`.
  `scripts/check-parity.sh` now exits zero.
- Periodic SOAP (Task 24.13.2): the neighbour search now extends the cutoff by
  `sigma sqrt(-2 ln 1e-3)` like DScribe's Gaussian padding, and periodic
  self-images carry half weight. A one-atom cubic cell and the 68-structure
  catalogue campaign match DScribe within 5e-4.
- Periodic ACSF (Task 24.13.2): the neighbour list now stores the image-shifted
  position of every periodic neighbour, G4 pairs all unordered neighbour
  entries (including two images of the same atom), and the G4 blocks follow
  DScribe's row-major upper-triangular order. The 67 measured periodic
  structures, including the CoRE MOFs, match DScribe within 5e-6.
- Deduplication similarity-gate test (Task 16.3.2): the test used the
  conventional/primitive NaCl pair, whose fingerprint similarity is one, so
  no threshold below one could filter it. It now uses a 0.1 Angstrom
  distorted duplicate (similarity 0.9966) with a 0.999 gate.
- Charge- and hybridization-aware hydrogens (Task 24.7.15): a near-integer
  site charge now lowers the target valence, so a carboxylate O- receives
  no hydrogen, and the X-H angle follows the strongest bond (180 degrees
  for sp, 120 for sp2).
- Langevin centre-of-mass heating (Task 24.7.6): the thermostat noise also
  acted on the centre-of-mass mode while the temperature used the 3N-3
  internal degrees of freedom; the momentum is now projected out each step.
- Periodic-cell pressure (Task 24.7.6): the NPT pressure estimator used the
  atomic virial of wrapped positions, which is origin dependent; it now uses
  the calculator stress when available, and the NPT mean pressure tracks the
  barostat target.
- Ideal-gas enthalpy and Gibbs energy (Task 24.7.5): the translational
  contribution added a second `k_B T` term to `thermal_h` and `gibbs`; it now
  reuses the one already present in `thermochemistry`, matching ASE.
- The eV/Å³ to GPa conversion is the exact CODATA 2018 value
  `160.2176634` in the EOS, ML and Python paths, and the vibrational
  wavenumber factor uses the CODATA-derived `521.4708980082235`.
- The RDF double-counted self-image pairs in small primitive cells, which
  doubled the second-shell height relative to a conventional cell; each
  self-image now contributes one neighbor.
- `ParamSet::schema()` now emits valid JSON Schema draft 2020-12: `Choice`
  uses `enum` instead of the invalid `type: choice`, and bounds use
  `minimum`/`maximum` instead of `min`/`max`.
- Workspace archives are written in run-id order, so the same record set
  produces byte-identical ZIP bytes.
- The torsion sign now matches RDKit `GetDihedralDeg` and ASE
  `get_dihedrals` (ASE normalized from `[0, 360)`); the previous sign was
  opposite to both references.
- Python emits one `DeprecationWarning` per process and name, and the CLI
  warns for `--angle-tol=value` as well as for the separated flag
  (Task 23.4.2).
- `optimal_supercell` now minimizes ASE `find_optimal_cell_shape`'s length
  deviation around the rounded ideal matrix. The previous score mixed length
  and angle deviations and could return a different supercell with a higher
  ASE score; ties now break lexicographically and are documented.
- Symmetry triplets with uppercase axes (`1/2-X,+Y,-Z`, used by the COD
  glycine and paracetamol entries) now parse, and coefficients other than
  ±1 are rejected instead of producing a non-unimodular rotation.
- The element bundle keeps the full CIAAW atomic weights for Z <= 103
  (Bi, Th, Pa, U and several rare earths were rounded).
- Molecular point groups now classify D2d, D4d, D5d, D6d, C3h, C5h and C6h;
  allene and ferrocene no longer fail.

### Added

- Runnable RASPA 2.x export (Task 23.2.3): full run-directory layout,
  charged P1 framework, local and root force fields, pseudo atoms, molecule
  definitions, explicit Lorentz-Berthelot cross terms, neutral charge sum
  and automatic unit-cell repeats. A real RASPA 2.0.50 MOF-5/CO2 run exits 0
  with zero warnings.
- A sub-voxel pattern search refines the largest included sphere from the
  best grid samples; with the Zeo radii, D_i is exact (0.05 A) for HKUST-1,
  MOF-5, MOF-74 and UiO-66 (ZIF-8 still 0.50 A off). The PLD errors are now
  0.11-0.20 A, still above the 0.05 A target.
- `PoreOptions::zeo_radii` / CLI `--zeo-radii` / Python/WASM option selects
  the Zeo++ 0.3 radius table; the percolation graph no longer counts a
  cavity cut by the periodic boundary as a through-channel and now includes
  diagonal steps. The PLD is still a voxel threshold (errors 0.18-1.77 A at
  0.8 A against Zeo++), so Task 23.2.4 stays open.
- Zeo++ 0.3 pore reference for five prepared MOFs
  (`tests/reference/mof/zeo_pores.json`) and a regression guard that records
  the current LCD/PLD deviations; the 0.05 A parity is not claimed.

### Changed

- `mof_gcmc` is now a Metropolis grand-canonical Monte Carlo with
  translation, rotation, insertion and deletion moves, host-guest and
  guest-guest Lennard-Jones plus direct Coulomb energy, block-average errors,
  mol/kg and cm^3(STP)/g output. The former pressure-insensitive estimator is
  available as `mof::henry_screening`. On HKUST-1/CH4 at 298 K the loading now
  responds to pressure (2.3, 13.5 and 26 molecules/cell at 1, 10 and 100 bar);
  Ewald, Peng-Robinson and the RASPA 3-sigma acceptance remain open.
- `mof_widom` reports block-average `henry_error` and `mean_energy_error`.
- Phase 23.1 roadmap and documentation hygiene: stale subtasks reconciled,
  Phase 0 CI subtasks struck, the status page rewritten, and the GCMC, RASPA,
  MOFid and PLD results labelled as screening estimates or subsets.

### Documentation

- New roadmap Phase 23 (road to 2.0) with the 2026-12-10 project review:
  stale subtasks, wrong-by-design adsorption/porosity/MOFid results, binding
  debts and the 1.x deprecation release required before 2.0.

- New roadmap Phase 23 (road to 2.0) with the 2026-12-10 project review:
  stale subtasks, wrong-by-design adsorption/porosity/MOFid results, binding
  debts and the 1.x deprecation release required before 2.0.
- New roadmap Phase 24 (strict validation): every capability against
  standard libraries and measured data on a reference materials catalogue,
  with a validation matrix, test-strength lint, fuzzing, property tests and
  coverage/mutation floors.
- Phase 22 gains a start condition and subtasks 22.1.4-22.1.6, 22.2.3,
  22.3.3 and 22.4.4.

### Fixed

- Automatic indexing doublet ranking (Task 24.5.17): drop candidates whose
  prediction coverage is below 2 % and compare `M20` against the best cell in
  the same metric family (one tenth threshold) instead of the same
  completeness class. On the Cu K alpha rutile golden pattern the true
  tetragonal cell now ranks ahead of dense overfit cells, restoring space
  group 136 as the first automatic leading-cell row in Rust and Python
  without changing the Si/ZnO family ranking, the tetragonal
  `powder_index` winner or the perturbed-cell indexing tests.

- Powder indexing robustness and figures of merit (Task 24.5.13):
  normalized negative zeros when deduplicating monoclinic coefficient vectors
  (the previous enumeration duplicated the zero-cross-term combinations and
  exhausted the search budget), solved the monoclinic zero-cross-term `A, B, C`
  block before determining `D`, shortlisted monoclinic candidates by predicted
  reflection count, searched orthorhombic/monoclinic peak-window offsets with
  weak-line-aware subset ordering, and deferred least-squares refinement to
  the top 32 ranked cells. A diagonal subcell now replaces a larger cell only
  when it indexes at least as many peaks with no worse mean error, so the
  hexagonal ZnO `c/2` subcell no longer hides the true cell. LiFePO4 and
  gypsum recover the true lattice in the top five with dropped peaks and
  inserted impurity lines (`validation_indexing_robustness.rs`). GSAS-II
  5.11.2 `calc_M20` values on five golden cells are committed in
  `tests/reference/diffraction/indexing_fom.json` (generated by
  `scripts/reference/diffraction/indexing_gsas.py`); `validation_indexing_gsas.rs`
  matches its M20 convention and the independent Smith-Snyder `F_N` at 1e-3
  relative. GSAS-II 5.11.2 uses `Q20/(2 sum |dQ|)` without `N20` and exposes
  no `F_N`, recorded in `docs/algorithms/indexing.md`.

## [1.14.2] - 2026-11-18

Validation and correctness patch: the full corpus/archive campaign, real
engine runs, and the lattice/DFTB+ fixes it exposed.

### Added

- New [validation campaign](/guide/validation-campaign) guide page with the
  environment, full corpus, CoRE/QMOF/tmQM archives, real
  DFTB+/phonopy/MOFid/RASPA runs, WASM split, cargo-deny and benchmark
  results, the exact figures and the known gaps.
- Numeric spglib magnetic reference for three collinear groups
  (`crates/xtalforge-symmetry/tests/fixtures/magnetic-spglib.json`) and
  `crates/xtalforge-symmetry/tests/magnetic_golden.rs`; the UNI, operation
  and time-reversal counts match exactly under the axial convention.
- The full CoRE MOF 2019 v2 (19,081 CIF), QMOF v18 (20,372 CIF) and tmQM
  X1-X3 (108,541 complexes, 7.2 M atoms) archives were parsed and compared:
  0 geometry/density/stoichiometry differences, with the space-group
  tolerance-boundary cases recorded.
- A real phonopy 4.10 run with xtalforge UFF forces reproduces the diamond-Si
  Gamma optical mode (`749.212` vs `749.213 cm^-1`); the five split WASM
  packages build, load and stay under budget; and the benchmark baseline is
  regenerated on the validation CPU.
- The analysis page records the measured native-grid versus Zeo++ 0.3
  comparison for `D_i`, `D_f` and POAV, including the percolation-threshold
  semantics of `pore_limiting_diameter`.

### Fixed

- Standardized and primitive cells keep the correct lattice basis for
  non-orthogonal cells. The wrapper read moyo's column-major basis as a
  row-major array, which sheared hexagonal and triclinic cells (quartz
  reported `a = 5.492 A, b = 4.254 A, gamma = 116.6` instead of
  `a = b = 4.912 A, gamma = 120`) and made `symmetry standardize` return nine
  sites that expanded to 45 atoms. The corpus now matches spglib on all 70
  parseable cells.
- Niggli, Delaunay and Minkowski reduction read the reduced basis in the same
  wrong orientation; the quartz cell and the 71-file corpus now match spglib
  within `5e-7 A` and `7e-7` degrees.
- The DFTB+ writer emits a standalone GEN geometry (`write_dftb_gen`) with
  the species line, fractional coordinates, origin and three cell vectors,
  references it from the HSD, uses an `s` shell for H/He and requests
  `Analysis { PrintForces = Yes }`. A real DFTB+ 25.1 methane run parses to
  `-87.774977538 eV` and `0.015703 eV/A`, matching `detailed.out`.
- The workspace manifest loads with current Cargo: the facade workspace
  dependency sets `default-features = false`, and the CLI and Python crates
  opt back in.
- The PXRD audit reference applies the CIF Debye-Waller factors in the
  crystal basis; TiO2 now matches the WASM output and the browser battery
  passes 68/68.
- `cargo deny check` passes with a documented ignore for the unmaintained
  `chrono` advisory (`RUSTSEC-2026-0543`), and the Python stubs no longer use
  `Any`.

### Changed

- The magnetic symmetry comparison is numerical rather than hand-built: the
  spglib test files are still not redistributed, but the derived numbers are
  recorded.

## [1.14.1] - 2026-11-14

Closes the Phase 21 validation and packaging gaps.

### Fixed

- SOAP now includes the centre self term and uses the DScribe `oOeta`
  convolution; ACSF now matches DScribe's G1/G2/G3/G4 layout and ordered
  triple loop; MBTR now uses the DScribe `k=2` distance and `k=3` degree-angle
  blocks with integrated Gaussian broadening. Recorded DScribe fixtures match
  within `5e-4` (SOAP) and `5e-6` (ACSF/MBTR).
- ONNX ships a PyTorch-exported reference model; energies and forces match the
  reference within `1e-5 eV` and `2e-4 eV/Angstrom`.
- `ml_predict`, `ml_select` and `ml_append` are dispatched by the agent, so the
  active-learning workflow runs with all named verbs.
- Parquet and ONNX are included in the default wheels, CLI and WASM package;
  WASM uses byte buffers for both. The full WASM budget is raised accordingly.

### Notes

- The Python wheel tag on this machine may fall back to `linux_x86_64` because
  the local glibc is newer than the manylinux policy; the release runner uses
  `ubuntu-24.04` and produces the normal manylinux wheel.
- The MBTR triple layout follows DScribe's `j E(E+1)/2 + k + iE - i(i+1)/2`
  enumeration.

## [1.14.0] - 2026-11-14

Phase 21 makes xtalforge the preprocessing and inference layer for machine
learning on crystals.

### Added

- New `xtalforge-ml` crate and facade `ml` feature: canonical periodic crystal
  graphs with image offsets and typed arrays, exact GTO SOAP through l=5,
  ACSF G2/G4, k=1/k=2 MBTR and MOF RAC/pore features.
- Leakage-safe random, composition, matcher-cluster and prototype splits,
  extxyz/JSON/OPTIMADE importers and a CIF-directory importer.
- Linear `PropertyModel`, `Predictor` trait, dataset prediction and append,
  ensemble/committee uncertainty, uncertainty/farthest-point/diversity
  selection and a six-step active-learning workflow.
- Optional `ml-parquet` Arrow/Parquet container and `ml-onnx` tract inference
  with descriptor-based forces and stress.
- `xtalforge.widget.StructureWidget` anywidget preview reusing `scene_data`.
- CLI `ml` subcommands, 12 Python functions, 10 WASM exports, API/algorithm
  pages, a tutorial, 12 parity rows and the release version.

### Notes

- SOAP follows the published GTO power spectrum but is not numerically
  identical to DScribe; the algorithm page records the deviation.
- ACSF/MBTR are documented formulas, not bit-identical DScribe ports.
- ONNX has no bundled reference PyTorch fixture; the loader error paths are
  tested, and the Python bridge remains the route for message-passing models.
- Parquet and ONNX are optional features and stay out of the default wheels,
  WASM and CLI builds; JSON Lines stays the default dataset format.
- The active-learning workflow names the ML verbs; only `search` is dispatched
  by the agent today.

## [1.13.0] - 2026-11-14

Phase 20 adds structure generation and global search.

### Added

- New `xtalforge-generation` crate and facade `generation` feature:
  Wyckoff-constrained random crystals with seeded acceptance checks, rigid
  molecular crystals, the 80 layer groups, a fourteen-group rod catalogue,
  and reusable `layer_groups`/`WyckoffPosition` access.
- AIRSS-style random search and an evolutionary search with cut-and-splice
  crossover, displacement/strain mutations, UFF4MOF relaxation, matcher-based
  deduplication and energy ranking; checkpointed chunks and a `search` agent
  verb make both resumable inside Phase 16 workflows.
- Curated AFLOW/Strukturbericht prototype library with build and identify
  operations, plus ionic-radius/oxidation-state substitution proposals.
- Hypothetical MOF enumeration (topology × node × linker) with UFF4MOF,
  framework/pore descriptors, MOFkey duplicate marking, the global Kabsch
  orientation fit and functionalisation sweeps.
- CLI `generate` subcommands, 14 Python functions, 13 WASM exports, API,
  algorithm and tutorial pages, and 13 parity rows.

### Notes

- The prototype, rod and ionic-radius tables are documented curated subsets.
- The 10 000-seed statistics are documented but CI runs a smaller sweep.
- WASM searches are synchronous; callers use a worker for long runs, and
  checkpoints stay host-side because they need a filesystem.
- The complete PORMAKE bundle stays behind `mof-data` for package size.

## [1.12.0] - 2026-11-14

Phase 19 opens the library to the magnetism, alloy and spectroscopy
communities.

### Added

- Typed collinear and vector magnetic moments on sites, preserved by the P1
  expansion, supercells, slabs and the additive JSON schema; mCIF read/write
  with magnetic operations and crystal-axis moments.
- Magnetic space-group detection options, moment symmetrisation with
  per-site stabilizers, MAGMOM helpers and symmetry-ranked ferro/antiferro/
  ferri ordering enumeration.
- Partial occupancies as first-class data: disorder groups, composition,
  density and scattering weights; HNF supercells with symmetry-distinct
  decorations; multicomponent SQS correlations; cluster-expansion feature
  vectors.
- Nuclear neutron powder diffraction (constant wavelength and TOF), magnetic
  neutron scattering from site moments, kinematic SAED with an image buffer,
  and the phase 19 CLI/Python/WASM surfaces.
- IR intensities from Born effective charges, powder-averaged Raman from
  engine tensors, phonon DOS and inelastic-neutron mode weights.
- API pages for magnetism, disorder and spectroscopy, algorithm pages for
  magnetic symmetry, disorder enumeration, neutron/electron diffraction and
  spectroscopy, the magnetism tutorial and 10 parity rows.

### Notes

- spglib magnetic golden data is not redistributed; the magnetic cases are
  hand-built and the deviation is documented.
- mCIF magnetic operations are stored and round-tripped; applying a
  higher-symmetry magnetic asymmetric unit is limited to the explicit sites.
- Raman needs engine-provided polarizability tensors; no native model.
- Process execution and scheduler probes remain host-side.

## [1.11.0] - 2026-11-14

Phase 18 makes xtalforge the layer between a structure and a real simulation.

### Added

- `xtalforge-engines` crate and facade `engines` feature: versioned input-set
  presets for VASP, Quantum ESPRESSO, CP2K, LAMMPS, GULP, RASPA and ORCA,
  deterministic override merging and byte-identical files.
- Typed `CalculationResult` and parsers for vasprun.xml, OUTCAR, OSZICAR,
  EIGENVAL, DOSCAR, PROCAR, QE text/XML/bands/projwfc, CP2K, LAMMPS log/dump
  and GULP, plus Bader and DDEC charge readers.
- Band structures, direct/indirect/spin gaps, parabolic effective masses,
  total/element/orbital DOS, Gaussian smearing and the d-band centre.
- Workflow compute steps with scratch directories, parser registry, restart
  checkpoints, SLURM/PBS scripts, scheduler probes and the failure catalogue
  (SCF, ZBRENT, walltime, out-of-memory, missing pseudopotential).
- CLI `xtalforge engines presets|inputs|parse|bands|dos|script|failures`,
  Python `engine_*` functions and WASM `engine_*_info` exports.
- The "MOF from CIF to DFT band gap" tutorial, the electronic-structure
  algorithm page, engine fixtures with provenance and the Phase 18 parity rows.

### Notes

- Process execution and scheduler probes are host-only; WASM and Python write
  scripts and parse outputs, recorded as a parity exception.
- The engine fixtures are hand-written representative outputs under the
  repository license, not copied third-party data.
- No licensed POTCAR or pseudopotential content is generated; only names are
  emitted.

## [1.10.0] - 2026-11-13

Phase 17 closes the open subtasks and documented subsets that blocked
production use, before the scope widens in Phases 18-21.

### Added

- Full PORMAKE 0.2.3 topology/block bundle behind `mof-data`: 2,129 quotient
  nets and 867 blocks in lazy gzip files, with the conversion and license in
  `THIRD_PARTY.md`; the curated six-topology/eight-block subset stays embedded.
- On-demand CoRE MOF/QMOF download with a cache directory, SHA-256
  verification and an offline mode (`mof::fetch_core_mof`, CLI
  `mof database fetch`, Python `mof_fetch_database`, WASM
  `fetch_data_bundle`).
- Porosity completeness: probe-occupiable volume in A^3 and cm^3/g,
  accessible surface area in A^2 and m^2/g, percolating directions and a typed
  `PorosityReport`; the CLI/Python/WASM `porosity` output carries the fields.
- Aromatic hydrogen inference for SMILES (`embed_smiles_with_hydrogens`, CLI
  `--hydrogens`, Python `molecule_from_smiles(..., hydrogens=True)`, WASM
  `infer_hydrogens`), including aromatic bond order 1.5.
- Cubic/general indexing agreement (`indexing_agreement` and surfaces).
- YAML workflows (pure-Rust subset), YAML in the agent/MCP verbs, and the
  in-memory WASM runner `run_workflow_memory`; JSON stays canonical.
- Streaming XYZ/extxyz, LAMMPS dump and CIF writers with forces and custom
  per-atom columns; the readers expose the same columns.
- Fused structure-of-arrays neighbor search (no row-array materialisation).
- Intra-layer slab terminations, adsorption sites below the top layer, and
  `TerminationOptions` with defaults that preserve the 1.9 behaviour.
- Standardized-primitive structure matching, so a conventional/primitive pair
  matches directly; canonical orientation keeps the result deterministic.
- CrystalNN-style coordination with distance, solid-angle and
  electronegativity weights, documented against a pymatgen-shaped test set.
- `scripts/gate.sh` (one local gate with a summary table),
  `scripts/publish-npm-packages.sh`, the regenerated/verified golden data, a
  MOF playground tab and the Phase 17 documentation/parity rows.

### Notes

- `mof-data` is off by default and not enabled in the Python/WASM packages.
- The PORMAKE conversion drops self-loop edges and repeated index pairs that
  the quotient builder cannot express; the affected nets are not in the
  bundle.
- The probe-occupiable volume equals the accessible voxel volume; Zeo++'s
  sphere union is not reproduced, as documented on the algorithm page.
- YAML rejects anchors, aliases, tags, block scalars and multi-document files.

## [1.9.0] - 2026-11-13

Phase 16 makes high-throughput runs reproducible, inspectable and shareable.

### Added

- Versioned JSON workflows with `read`/`transform`/`analyse`/`compute`/`write`
  steps, a published JSON Schema, deterministic input expansion, per-item
  error isolation, checkpoints/resume, CLI `xtalforge run`, Python
  `Workflow.run` and agent/MCP `workflow_*` tools.
- `Provenance` records (version, options, input SHA-256, bundle versions, seed)
  with structure-metadata helpers and embedding in CIF, extxyz and project
  files; `xtalforge provenance` and Python `xtalforge.provenance`.
- JSON Lines datasets with typed properties, structure deduplication using the
  matcher plus a fingerprint prefilter, and composition/RDF/Coulomb/SOAP-like
  descriptors; Python `xtalforge.Dataset` with pandas/polars views.
- The high-throughput tutorial over a CoRE MOF subset, the workflow schema
  asset, API pages and parity rows.

### Notes

- Workflows are JSON; `.yaml`/`.yml` files load only when their content is
  JSON. A YAML parser is not a dependency in this release.
- WASM exposes workflow metadata but cannot run workflows that read and write
  files; the filesystem exception is recorded in the parity matrix.
- The SOAP-like descriptor is a documented approximation, not exact SOAP.

## [1.8.0] - 2026-11-13

Phase 15 makes performance and scale a tested contract.

### Added

- Comparative benchmark suite (`benches/compare/`) against gemmi, spglib, ASE
  and pymatgen, a committed baseline, `scripts/check-bench.sh` with a 10 %
  regression gate, and the reproducible performance page.
- Structure-of-arrays `P1Arrays`/`NeighborArrays`, lazy symmetry expansion,
  streaming XYZ/LAMMPS/CIF readers, a parallel UFF energy/force path with a
  fixed-order reduction, and the `huge` limits preset.
- Split WASM packages (`core`, `symmetry`, `analysis`, `build`) with per-package
  budgets, gzip/lazy loading for the UFF, RCSR, ICSD and k-path bundles, and
  `scripts/check-cli-start.sh` (cold `info` median around 5 ms).
- One-million-atom supercell benchmark and a regression test for the corrected
  repeat bound.

### Changed

- The facade now has optional `analysis`, `build`, `ff`, `mof`, `modules` and
  `agent` features; the default `full` keeps the previous surface. Disabling
  default features now selects the base tier (core/io/symmetry/view/commands).
- Several embedded data files are stored as gzip and decompressed on first use.

### Fixed

- `Structure::supercell` no longer truncates repeats above about four
  (50 x 50 x 50 now builds 1,000,000 atoms).

## [1.7.0] - 2026-11-13

Phase 14 closes the scientific subsets that were still simplified in `1.6.0`.

### Added

- Diffraction: Caglioti/pseudo-Voigt/TCH profiles, FCJ asymmetry,
  monochromator polarisation, X-ray/neutron/electron radiation, anisotropic
  `U_ij`, refinable `eta` and profile parameters, single-crystal structure
  factors and HKL export, kinematic electron diffraction, whole-range peak
  refinement, persistent parameter sets and Pareto sweeps.
- Force fields: `CellFreedom`, external pressure, cancellation/progress and
  trajectory output in optimizers, scans and MD; generic scan coordinates
  (cell parameters and collective variables), resumable checkpoints, NVE,
  Langevin, Nose-Hoover and NPT molecular dynamics with explicit seeds.
- Structure operations: slab cuts carry severed bonds and report the real
  `cut` count; explicit bonds propagate through symmetry images; pair-specific
  bond ranges and the metal-metal switch; the remaining undoable command types.
- Meshes: vertex normals, OBJ, glTF 2.0 and GLB export.
- Reports: HTML and JSON renderers, module registry listings and the
  `xtalforge modules` command.
- Data: NIST neutron coherent scattering lengths and named instrument presets.

### Changed

- The calculated PXRD and Rietveld paths use the new profile model; the old
  option structs and numbers remain available.
- The slab `cut` count is no longer a placeholder.
- The WASM package budget moves to 5376 KiB for the Phase 13 additions.

### Notes

- Real DFTB+/xTB execution still needs the corresponding binary (and DFTB+
  Slater-Koster data) locally; the runner reports availability instead of
  pretending the engine ran.
- The indexing-engine agreement and powder demo remain open under 14.1.5.

## [1.6.0] - 2026-11-13

Phase 13 makes xtalforge interoperable with the objects and files users
already work with. The public API is additive.

### Added

- Python object adapters: `Structure.from_ase`/`to_ase`, `from_pymatgen`/
  `to_pymatgen`, `to_phonopy_atoms`, `from_rdkit`/`to_rdkit`, the
  spglib-shaped `get_symmetry_dataset` and the native `AseCalculator`.
  Optional packages are imported only when an adapter is called.
- File formats: Quantum ESPRESSO `pw.x` input/output, CASTEP `.cell`,
  FHI-aims `geometry.in`, CP2K, ABINIT, CRYSTAL, mmCIF/PDBx, a PDB reader,
  OUTCAR, `vasprun.xml`, MOL2, SDF/MOL and extxyz properties.
- Remote data: `net`-gated OPTIMADE, COD and Materials Project fetchers with
  a deterministic cache, `optimade_export`, CLI `fetch`, and browser
  `fetch_optimade`/`fetch_cod` in the WASM package.
- Python entry-point plugins in `xtalforge.plugins`, an installable template
  in `examples/python-plugin`, and the plugin guide.
- Migration guides from ASE, pymatgen and spglib; the interoperability API
  page and 10 parity rows.

### Changed

- The CLI reads and writes through the complete format registry instead of
  the original CIF/POSCAR/XYZ switch.

### Fixed

- PDB is now readable as well as writable, and CIF/mmCIF accepts Cartesian
  `_atom_site` coordinates.

## [1.5.1] - 2026-11-13

### Added

- The xtalforge icon in the README, the docs favicon/logo/Open Graph image,
  the PyPI and npm package READMEs, and every crates.io package page; the
  repository also ships a 1280x640 social-preview image and the AppStream
  metadata lists `1.5.0`.

### Changed

- Refresh the documentation after `1.5.0`: roadmap status and release list,
  API index with the object API page and the split Python/TypeScript stub
  sources, and the open Phase 12 follow-ups in `README.md` and `AGENTS.md`.

## [1.5.0] - 2026-11-13

Phase 12 makes the Python and JavaScript surfaces object-oriented and
array-native while keeping the 1.x text/dict API. The public API is additive.

### Added

- Python `Structure` object API: `to_dict`, `write`, `positions`,
  `frac_positions`, `cell`, `numbers`, `from_arrays`, `set_positions`,
  `ff_energy`, `add_hydrogens` and `_repr_html_`; the common free functions
  accept a `Structure` as their text argument.
- Typed result classes (`SymmetryDataset`, `PxrdPattern`, `PorosityReport`,
  `OptimizeResult`) that remain dict-compatible, and `mypy --strict` stubs
  without `Any` (`scripts/check-python-stubs.sh`).
- Python batch helpers (`xtalforge.batch.read/detect_symmetry/pxrd`) with
  input order preserved, and the `pxrd(..., threads=)` keyword.
- WASM `Structure` handle (parse once, `fromText`/`fromCif`, supercell, slab,
  P1, symmetry, PXRD, energy, hydrogens, positions/cell/numbers arrays) and
  `scene_buffers`, `pxrd_buffers`, `mesh_buffers` typed-array exports.
- `crates/xtalforge-wasm/ts/xtalforge-object.d.ts` typed interfaces checked by
  `scripts/check-ts-any.sh`; `js/structure-registry.js`, `js/worker.js` and
  `js/node.js` for finalization, Web Worker and Node workflows.
- `docs/api/objects.md` and 7 parity rows.

### Fixed

- The `pxrd` Python function accepts a worker count without changing results.

## [1.4.0] - 2026-11-12

Phase 11 closes the 2026-11-11 usability audit. The public API is additive:
the CLI gains accurate help, a real thread option, error categories,
structured warnings, pipelines, `doctor`, molecules, sketches, fragments,
substitution and guests; the facade gains current docs, one-call IO and a
wider prelude; SMILES/sketch/fragment/substitution/guest now exist on all
surfaces.

### Added

- CLI `doctor`, accurate `convert`/`build` help generated from the registered
  lists, `--threads` wired to a scoped Rayon pool, `--spacegroup` overrides,
  `--out -` JSON pipelines and `molecule`, `sketch`, `fragment`, `substitute`
  and `guest` commands.
- `Error::category()` on every crate error and `category` in the CLI/WASM JSON
  error objects; Python `error_category(code)`.
- Structured `StructureWarning` entries (`code`, `message`, `atoms`, `fields`,
  `hint`) in the structure summary, CLI, Python and WASM.
- Facade `read`, `read_str` and `write`, `ReadResult`, and a wider `prelude`.
- Python `read`/`write`, `set_threads`, `deprecation_warning`,
  `molecule_from_smiles`, `sketch_roundtrip`, `fragment_library`,
  `fragment_structure`, `substitute_structure` and `place_guest_structure`;
  the `pxrd` function accepts `threads=`.
- WASM `read`, `molecule_from_smiles`, `sketch_roundtrip`,
  `fragment_library_info`, `fragment_info`, `substitute_info`,
  `place_guest_info` and `deprecation_warning`.
- `docs/api/usability.md`, `docs/api/naming.md`, `docs/guide/deprecation.md`
  and `docs/guide/recipes.md` with 30 task-oriented recipes; 11 new parity
  rows.

### Fixed

- The CLI no longer claims three formats or two builders; the help lists every
  registered format and builder.
- `--out -` always emits the versioned structure document, so the documented
  stdin/stdout pipeline works without temporary files.

## [1.3.0] - 2026-11-12

Phase 10 makes xtalforge a MOF platform: experimental CIFs can be checked and
cleaned, deconstructed into nodes, linkers and a topology, described with the
standard geometric and adsorption descriptors, modified, and screened in
batches. The public API is additive.

### Added

- MOF checking and cleaning: `mof_check` (overlaps, fragments, valence,
  disorder, metal coordination, charge), `mof_solvent_remove` with the
  embedded solvent table and the CoRE FSR/ASR policy, `mof_disorder` and
  `mof_charge_balance`.
- Framework understanding: `mof_deconstruct` (all-node SBU/linker split and
  contracted quotient net), `mof_mofid` (canonical unit SMILES, topology,
  `MOFid` string and SHA-256 `MOFkey`), `mof_open_metal_sites` and
  `mof_descriptors`.
- Native porosity: `mof_pores` with periodic union-find PLD, LCD, accessible
  surface area in m2/g and m2/cm3, accessible volume, void fraction, channel
  dimensionality and the geometric pore-size distribution.
- Adsorption: `mof_guests` (TraPPE CO2, N2, CH4, H2, H2O),
  `mof_forcefield` (UFF/EQeq host, Lorentz-Berthelot mixing),
  `mof_widom` (Henry coefficient and heat of adsorption), `mof_gcmc`
  (single-component isotherm), `mof_energy_grid` and `mof_raspa` input export.
- Modification: `mof_functionalize` (NH2/OH/CH3/F), `mof_defects` (missing
  linker and cluster defects with formate/water/hydroxide caps),
  `mof_interpenetrate`, `mof_stack_layers` and `mof_mixed` (ordered orbit or
  seeded random mixed-metal/linker frameworks).
- Screening: `mof_read_database` for CoRE MOF and QMOF directories,
  `mof_screen` for a resumable descriptor/Henry table with MOFkeys and
  `mof_deduplicate` (MOFkey first, structure matcher for ties).
- CLI `mof` subcommands (`check`, `solvent-remove`, `disorder-resolve`,
  `charge-balance`, `deconstruct`, `mofid`, `open-metal-sites`,
  `descriptors`, `pores`, `adsorption`, `modify`, `database`), Python
  functions and WASM JSON exports. `docs/api/mof.md`,
  `docs/guide/mof-workflows.md` and two new algorithm pages document the
  phase; the parity matrix gains 23 rows.
- `P1Atom` disorder groups, the MOF host-guest data files and the new
  `mof-data` feature flag.

### Fixed

- The MOF checker does not report a charge imbalance for a metal-free
  covalent framework; charge balance is assessed only when metals are
  present.

## [1.2.0] - 2026-11-11

Phase 9 adds the core operations of a standard crystal library beyond the
Crystal-Builder parity of `1.1.0`. Every capability is available in the Rust
API, the CLI, Python and WebAssembly, and the public API is additive.

### Added

- Structure comparison: `match_structures` (Niggli reduction, integer lattice
  mapping, supercell matching, species comparators), `periodic_rmsd`,
  `kabsch_alignment` and `group_structures`. CLI `compare` and `group`.
- Structure edits: `deform` (Voigt strain, deformation gradient, target volume
  and density), seeded `rattle`, `edit_structure` (add, remove, replace, move,
  species maps, partial replacement, sort and wrap) with undoable commands,
  matched `interpolate` and `optimal_supercell` (ASE
  `find_optimal_cell_shape` objective).
- Local environments: periodic `voronoi` with exact half-space clipping and
  solid angles, `coordination` with cutoff/Voronoi/CrystalNN strategies and
  continuous shape measures, `bond_valence_sums`, `oxidation_states` (ICSD
  MAP search with charge balance), `radial_distribution` (total and partial
  RDF/PDF, running coordination), bond-angle distributions and
  `structure_fingerprint`.
- Surfaces: `unique_miller_indices` under the detected point group,
  `slab_terminations` (symmetric slabs, dipole and polar report, minimal
  slab), the `wulff` construction and `adsorption_sites` with
  `place_molecule`.
- Defects and disorder: symmetry-unique `vacancies`, `substitutions` and
  `interstitials` with minimum-image supercells, `orderings` ranked by an
  in-process Ewald sum, `special_quasirandom` with pair/triplet correlation
  reports, `lattice_matches` and `stack_slabs` heterostructures.
- Mechanical and thermodynamic basics: `elastic_tensor` from analytic stress
  finite differences with Voigt-Reuss-Hill moduli and a stability flag,
  `eos_fit` (Birch-Murnaghan, Vinet, Murnaghan with errors) and
  `convex_hull` (formation energies and a two-phase simplex hull distance).
- The CLI gains `compare`, `group`, `deform` and the `features` command group;
  Python gains the corresponding functions; WASM gains JSON-returning
  exports for every operation.
- Documentation: `docs/api/features.md`, algorithm pages for comparison,
  local environments, surfaces, defects and mechanics, and a parity matrix
  with 29 new rows.
- Roadmap to `2.0.0`: Phases 9-17, focused on MOFs (core features beyond
  Crystal-Builder parity, the MOF platform, usability audit and 1.x polish, native bindings, ecosystem interoperability, scientific completeness, performance,
  workflows and the 2.0 redesign), with the 2026-11-11 usability findings.

### Fixed

- `P1Atom` carries the disorder group of its parent site, so orderings and
  SQS generation can find partial occupancies after the P1 expansion.

## [1.1.0] - 2026-11-11

First feature release after `1.0.0`, published on 2026-11-11. It adds the 3D
playground and the end-to-end audit battery, exposes the scene and
text-returning WASM helpers, and folds in the fixes from the functional audit
of every surface (Task 8.9). The public API remains backward compatible: the
new JSON and object fields are additive.

### Added

- The [3D playground](/playground) in the docs: load, transform and build a
  structure with the WASM package and inspect the same Rust scene in an
  orbitable WebGL view.
- `scene_data` on the WASM, Python and CLI (`mesh --scene`) surfaces, and
  `n_atoms` in the WASM structure summary, so a viewer no longer reconstructs
  geometry in JavaScript.
- Text-returning WASM variants of the symmetry transforms and the carbon/MOF
  builders (`to_p1_text`, `primitive_text`, `standardize_text`,
  `asymmetrize_text`, `set_space_group_text`, `change_setting_text`,
  `reduce_text`, `lower_to_subgroup_text`, `build_graphene_text`,
  `build_nanotube_text`, `build_c60_text`, `build_c20_text`, `build_mof_text`,
  `build_ribbon_text`, `build_twist_text`, `build_ztc_text`,
  `build_schwarzite_text`, `build_polymer_text`, `hydrogens_text` and
  `ff_optimize_text`).
- The end-to-end audit battery (`tests/e2e/`): 68 Playwright checks against
  gemmi, spglib, ASE and NumPy references, plus deterministic 3D screenshot
  goldens, and `scripts/e2e.sh` to run it. The playground UI checks cover the
  tabbed panels, atom selection, the Brillouin zone, the powder plot, UFF
  energy, exports, fullscreen, porosity, the MOF builder and all four powder
  refinement methods.
- A guided **Tour** tab in the playground: seventeen steps that load a sample
  or run a builder, set the camera and open the tab where the result is read
  (CIF reading, space group, Brillouin zone, measures, supercell, slab, PXRD,
  nanotube, twisted bilayer, C60, MOF, disordered carbon, polymer, porosity,
  force field, powder refinement and export). The powder plot gains a 2θ axis,
  hkl labels for the strongest lines, I/I0 in the table and recalculates when
  the structure changes; the structure panel adds the disordered-carbon
  builder.
- `build_carbon_text` on the WASM surface returns the disordered carbon as CIF
  for a viewer.

### Fixed

- PXRD intensities used the Z-based Gaussian form factor
  `Z exp(-0.5 Z^(2/3) s^2)` for every element, so relative intensities were off
  by up to 50 % (rutile `(1 1 1)` 28 % of `(1 1 0)` instead of 19 %). The
  neutral-atom International Tables (1992) coefficients are now embedded for H
  to Cf and the Si, NaCl, Fe and rutile patterns match an independent
  calculation to 0.1 %. Rietveld/Le Bail/Pawley stages that start from the
  calculated pattern inherit the change.
- `commensurate_twist` ignored the requested angle: it rounded every twist to
  0 or 60 degrees, and its "60 degree" variant shifted both layers. It now
  builds the commensurate moire cell (`(2, 1)` for 21.79 degrees, 14 atoms per
  layer) and records `twist_angle` and `twist_indices`; `n x m` repeats the
  moire cell.
- `build_polymer` packed the chain into a cube shorter than the chain, so the
  periodic images overlapped (C-C 0.67 Angstrom, coordination 5-7 for
  polyethylene). The repeat units are now joined head to tail along `a` into a
  periodic chain and the cross-section sets the density.
- `embed_smiles` had no bond-angle term, so rings collapsed (benzene with
  1.17 Angstrom 1-3 contacts and non-planar). Angle targets from the
  hybridization (180, 120, 109.47 degrees) are now part of the relaxation and
  the default iteration count is 1500.
- `build_carbon` placed carbons at mesh-patch centres without relaxing them,
  so atoms could sit 0.15 Angstrom apart, and put edge terminations along the
  sheet normal instead of the free in-plane valence. The dual graph is now
  relaxed to 1.42 Angstrom bonds and 120 degree angles, terminations follow
  the free valence, and a termination that would overlap another atom is
  dropped and reported as a bare edge. Termination and graph bonds that
  cross the cell boundary now carry their lattice image; before, 71 of the
  default dia build's bonds were stored without it and drawn 23-33 Angstrom
  long across the cell.
- `P1Cell::expand` and `Lattice::wrap` turned a tiny negative coordinate
  (such as -1e-32 from a Cartesian round trip of 0) into exactly 1.0. The UFF
  view then held a duplicated atom, so `ff vibrations` on silicon reported
  modes of +-14 000 cm^-1 (energy +1028 eV after the Hessian displacements).
  Coordinates now stay in `[0, 1)`; silicon gives three zero acoustic modes and
  degenerate optical modes.
- `le_bail` and `pawley` subtract a SNIP background before extracting
  intensities and `le_bail` uses the profile-weighted partition; on rutile
  with a 50-count baseline R drops from 0.69 to 0.27.
- MOF nodes are oriented with a Kabsch fit over every connection-to-edge
  assignment instead of the greedy mean-direction rule, so planar nodes in
  `srs`/`hcb` no longer force linkers to be stretched 0.55-1.26 times.
- `build_ztc` and `build_schwarzite` return three-coordinate sp2 carbon (the
  relaxed dual of the remeshed gyroid/Schwarz P surface, with explicit bonds)
  instead of mesh vertices with coordination 5-8; their sampled grid now
  includes the closing plane, so `ztc_surface_mesh` and
  `schwarzite_surface_mesh` are closed across the cell faces.
- Wyckoff letters are matched on the input coordinates when the input basis
  is conventional, so they follow the input origin like spglib and the CIF
  (silicon in origin choice 1 is `8a`, not moyo's `8b`).
- `eeq_charges` is now EEQ2019 (multicharge parameters, coordination-dependent
  electronegativity, erf-damped Coulomb) instead of a copy of QEq; isolated
  water gives O -0.598 like the sci-form/dftd4 reference.
- `refine_phase` with `refine_cell` starts from a Pawley cell (new first stage
  `pawley_cell`), so a cell 1 % off no longer traps the refinement.
- `build_mof` refuses two metal-free carboxylate blocks, whose oxygens would
  overlap, instead of returning the overlapping framework.
- `build_ztc` refuses cells below 12 Angstrom and `build_schwarzite` below 8
  Angstrom, where the surfaces cannot hold three-coordinate carbon.
- `eeq_charges` uses an Ewald sum for the periodic Coulomb term (MOF-5 Zn was
  +4.4 with the real-space cutoff).
- Python `ff_charges` and WASM `ff_charges_info` accept `eeq`; the CLI `info`
  JSON and text carry `n_atoms`; WASM errors that were bare strings are now
  `Error` objects with `code = "invalid_input"`; PXRD reflections with equal
  two-theta are ordered identically on native and WebAssembly builds.
- A refinement panel in the playground (Powder tab): load the bundled
  synthetic rutile pattern or a file and run Le Bail, Pawley (with size and
  strain), Rietveld or the automatic run, with an observed/calculated/
  difference plot; the tour has a matching step (seventeen steps).
- The automatic powder result exposed only the quick cubic-index edge as its
  `cell`, so the refinement panel and the CLI table showed the indexing
  candidate as the "best" cell. CLI, Python and WASM now also return
  `best_cell`: the Pawley-refined cell of the leading candidate, or its
  indexed cell when the Pawley stage was skipped (rutile automatics report
  a = 4.5993 Angstrom instead of the indexed 4.5902 Angstrom).
- Running a builder or transform in the playground left the sample selector
  on a stale sample id; it now shows "Built or transformed", and the nanotube
  tour step looks from +x so the tube lies across the view.
- Python `powder_lebail`, WASM `powder_lebail_info` and
  `powder_pawley_width_info`; WASM Pawley results carry `size`, `strain` and
  the fitted `calculated` profile. `scripts/check-surfaces.sh` and the release
  checklist compare 97 fields across CLI, Python and WASM.
- `fit_phase` refines the constant background with the scale, as documented
  (the automatic run's phase Rwp on rutile drops from 1.05 to 0.33).
- The CLI Rietveld uses the library's default iteration count, like Python
  and WASM, and exits quietly (status 141) when its output pipe closes instead
  of panicking.
- The playground radiation selector was empty: seven static `<option>`
  elements were hoisted into one static block that Vue cannot insert into a
  `<select>`. The options are now rendered from a list.
- The playground twisted-bilayer form called the builder with `m = 0`, which
  is rejected; it now defaults to the `(2, 1)` cell at 21.79 degrees.

- `Structure::supercell` copied only the asymmetric sites, so a supercell of a
  symmetric structure lost its symmetry expansion (a `2 x 2 x 2` silicon
  supercell had 8 atoms instead of 64, in the CLI and WASM). It now expands
  the P1 cell first through `Structure::as_p1`; the CLI size estimate and the
  supercell tests use the full-cell count.
- `Structure::is_p1` trusted only the Hall symbol, so a CIF with an explicit
  operation loop and no space-group name was treated as P1 and reported the
  wrong formula, density and charge. It now also requires every operation to
  be the identity.
- The CIF-inspector demo's inline silicon CIF lacked the centring translations
  and reported one atom and 0.29 g/cm3; it now uses the Hall symbol and shows
  `Si8` and 2.329 g/cm3.
- The WASM structure summary now includes the P1 `n_atoms`, matching Python
  and the whole-cell formula work released in `1.0.0`.
- `brillouin_zone_for_structure` detects the primitive cell, so silicon and
  rock salt (fcc), bcc iron and other centred cells no longer return the cube
  of the conventional reciprocal cell. The clipping now starts from a cube
  large enough for anisotropic cells, so graphene returns its hexagonal prism
  instead of a box; the cap ordering also works for non-unit plane normals.

### Changed

- The WASM budget moves from 3904 to 3968 KiB for the audit fixes (IT92
  table, commensurate twist, periodic polymer, embedder angles, carbon
  relaxation, ZTC/Schwarz P dual, Le Bail/Pawley background, MOF quaternion
  fit and `build_carbon_text`; 3943 KiB measured).
- The WASM release budget moves from 3840 to 3904 KiB for `scene_data`,
  `n_atoms` and the text-returning builders (3845 KiB measured).

## [1.0.0] - 2026-11-10

First stable release, published on 2026-11-10 on crates.io (13 crates), PyPI
(7 platform wheels plus an sdist), npm, the GitHub release and GitHub Pages.
The public API is frozen and changes follow the SemVer policy in
`docs/api/stability.md`. This release incorporates the fixes accepted during
the `1.0.0-rc.1` stabilization period.

### Fixed

- `Structure::formula`, `cell_contents`, `cell_mass`, `density`, `z` and
  `total_charge` (and therefore `info`, `structure_info`, the agent `info` verb,
  Python and WASM summaries) counted the asymmetric unit, so every structure
  with symmetry operations reported the wrong formula, density and charge: NaCl
  read from a CIF showed `Na Cl` and 0.55 g/cm3 instead of `Na4 Cl4` and
  2.19 g/cm3. They now use the P1 expansion; `z` is the gcd of the element
  counts.
- The CIF reader records `coincident_atoms_warning` when atoms of different
  sites coincide in the P1 cell with total occupancy above one (a file that
  lists the whole cell under a non-P1 group), and the CLI `info` prints it and
  `symmetry_warning` on standard error.
- Writing to a device such as `/dev/null` works: atomic writes rename the
  temporary file only for regular files, so devices and FIFOs are written in
  place.
- `graphene`: the atoms were stored with Cartesian coordinates as fractional
  ones and the `b` vector used `nx/2` instead of `ny/2`, so the sheet was
  distorted (bonds of 1.07 Angstrom) and not a supercell when `nx != ny`.
- `nanotube`: the strip was not restricted to one circumference, the
  translation vector used `gcd(n, m)` instead of `d_R = gcd(2n + m, 2m + n)`
  and the atoms were not rolled onto a cylinder. (5,5) had 166 atoms and 537
  bonds; it now has the 20 atoms and 30 bonds of the chirality formula. The
  nanotube cell is now `2R + vacuum` on `a` and `c` with the axis along `b`.
- `nanoribbon`: the vacuum stretched the strip instead of adding empty space;
  the bonds are 1.42 Angstrom again.
- `structure_info` (and the CLI `info`, Python and WASM equivalents) rejected
  the versioned `{"schema_version", "structure"}` envelope that `--json`
  commands write, so `xtalforge --json supercell ... | xtalforge info -`
  failed; both forms are accepted now.
- `powder index` (cubic search): a face-centred pattern indexed on a larger
  multiple of the true cell (NaCl returned 7.94 Angstrom); the smallest cell
  among equally good candidates is now chosen.
- `mof build`: the topology cell was fixed, so a long linker was squashed
  (0.45x for stilbene in `pcu`) and thousands of atoms overlapped; the builder
  now fits a uniform cell scale to the linker (`cell_scale` metadata). A node
  with the wrong connection count, a linker with more than two arms, a linker
  scale outside 0.8-1.25 and atom pairs closer than 0.9 Angstrom are reported
  in `warnings`, and the CLI prints them on standard error.
- `powder rietveld --refine` always modelled the Cu K alpha doublet, so a
  single-wavelength pattern drove the ADP multiplier to its bound; the new
  `--no-doublet` flag matches Python's `doublet=False`.
- `powder automatic` / `run_automatic`: the peak search did not subtract the
  background, so on a noisy pattern with a raised baseline every noise maximum
  was a peak, the indexing returned a wrong cell (16.5 Angstrom for NaCl) and
  the run did not finish in five minutes in a release build. It now subtracts
  a SNIP background and applies a noise-based threshold; the same pattern runs
  in 2.4 s and returns Fm-3m first. `PeakOptions::noise_limited` exposes the
  same search and `powder index --background` uses it (a = 5.614 instead of
  16.5).

### Tests

- Phonons of fcc argon with UFF (`phonon_argon.rs`) and the CLI `--no-doublet`
  flag have regression tests.
- Regression tests cover the whole-cell properties and the coincident-atoms
  warning, the versioned `structure_info` envelope, atomic writes to devices,
  the graphene/nanotube/ribbon geometry, cubic indexing, the MOF cell fit,
  background-subtracted peak search and the CLI warning output.
- `xtalforge-wasm` has a browser suite (`tests/browser.rs`) that runs with
  `wasm-pack test --headless --chrome`; the Node suites are unchanged.

### Documentation

- Added 29 diagrams with one shared style under `docs/public/diagrams/`
  (animated SVG; every procedure page: lattice, neighbours, supercell, slab,
  bonding, rings, P1, CIF, formats, prepare, UFF, optimisation, Ewald, PXRD,
  indexing, Le Bail, Pawley, Rietveld, extinction, symmetry, nets, MOF, carbon
  builders, vibrations, limits, validation, agent, measures) and embedded them
  in the matching algorithm pages.
- Audited the algorithm and API pages against the code. Corrected the powder
  instrument description (no wavelength or Caglioti terms), the distance-grid
  sampling and surface area, the optimiser cell freedom, the ellipsoid scale
  factors, the error mapping of the CLI and Python bindings, the quick-start
  version pin and the MOF entry point; recorded the resulting known subsets in
  the roadmap.
- Corrected the quick-start (`structure_info` takes structure JSON; use
  `Structure.from_cif` / `read_cif` for CIF), the WASM size figures, the
  migration table (no `modules` CLI command, no separate powder crate) and the
  stale Phase 0 status and `AGENTS.md` gap list; documented the Pawley
  profile-mismatch caveat.
- Corrected the API examples so every Rust snippet compiles (missing `use`
  lines and the `Calculator` trait, `ParamSet::with_param`, `f64` supercell
  matrices), the `CommandStack::push` signature, the error-code tables
  (`limit_exceeded`, `symmetry`), the isosurface algorithm name (marching
  tetrahedra) and the `external` feature wording.
- Corrected the QEq kernel description (hardness only, truncated 12 Angstrom
  sum) and stated that EEQ equals QEq at the default dielectric, the duplicated
  external-validation bullet and the tutorial commands (`powder lebail/pawley`,
  `build graphene/nanotube` take positional arguments).

## [1.0.0-rc.1] - 2026-11-10

The first release candidate for 1.0.0, published on 2026-11-10 on crates.io
(13 crates), PyPI (7 platform wheels plus sdist), npm, the GitHub release and
GitHub Pages. The public API is frozen; the stabilization period accepts fixes
only, then `1.0.0` follows.

### Added

- Phase 8 Task 8.5: distribution metadata. Every published crate has an
  `include` allow-list (src, its own data bundle, the agent skill), docs.rs
  metadata, and `scripts/check-package.sh` checks the tarballs and the 12 MB
  ceiling. The release workflow builds abi3 wheels for manylinux/musllinux
  (x86_64, aarch64), macOS (x86_64, arm64) and Windows; `xtalforge` gains
  `completions <shell>` and `man`; crates.io publication includes the agent
  crate.
- Phase 8 Task 8.6: regression benchmarks for symmetry, UFF, PXRD and the
  distance grid with `scripts/check-bench-budget.sh`, determinism tests across
  threads, a deterministic mutation harness for every text parser and the
  project archive, and a limits audit at and beyond every budget.
- Phase 8 Task 8.7: tutorials for eight end-to-end workflows, the
  Crystal-Builder migration guide, and consolidated algorithm pages for
  analysis, builders, the MOF builder, the powder pipeline and modules with a
  coverage index.
- Phase 8 Task 8.8: the API stability and SemVer page, a compile-time freeze
  test for representative signatures, and a closed parity matrix with every
  exception recorded.
- Phase 8 Task 8.4: the machine-learning bridge and model cache. Python
  `MlCalculator` wraps any ASE calculator (MACE, ORB-v3, MatterSim) and maps
  energy, forces and stress to eV, eV/Angstrom and GPa; `ml_backends()` probes
  the modules. The CLI `models list|fetch|verify|remove` and
  `xtalforge_ff::models` record URL, license and SHA-256 in a user cache and
  never bundle weights. MACE-MP-0 (small) golden data covers H2, water and
  methane within 1e-6 eV, 1e-5 eV/Angstrom and 1e-6 GPa, with timings.
- Phase 8 Task 8.3: open extension registries and a Python plugin surface.
  `FormatRegistry`, `ScalarRegistry` and `StyleRegistry` join the existing
  calculator and module registries; `examples/plugin` is a buildable crate
  that registers a format, a calculator, a module, a scalar and a style.
  Python `Plugins` registers callables as modules, calculators and formats,
  with JSON in/out and typed errors. The draw-style enum stays closed; the
  open part is the settings preset, recorded in `docs/api/plugins.md`.
- Task 0.9: bundle a 14-structure subset of the QMOF Database (CC BY 4.0,
  Figshare 13147324 v18) and validate the reader against the tabulated atom
  count, volume, density and formula; four P1 files recover their QMOF space
  group at `symprec 0.01 A`, and a CIF round-trip preserves the cell.
- Task 0.9: bundle an 18-complex subset of tmQM 2024 (MIT, one complex per
  metal from Sc to Ir) and validate the XYZ reader against the header
  stoichiometry, the perceived metal coordination and an XYZ round-trip. UFF
  builds, types and evaluates every metal with finite forces.
- Task 0.9: bundle an 18-structure subset of the CoRE MOF 2019 public archive
  (CC BY 4.0, Zenodo 14184621) and validate against it. Every file parses,
  expands to P1 and bonds; four frameworks are checked against their own
  `_chemical_formula_sum`, every declared `_cell_volume` is reproduced within
  0.05 A^3, CIF round-trips preserve sites and volume, and HKUST-1 and ZIF-8
  give bounded PXRD and porosity numbers.
- Phase 8 Task 8.2: `xtalforge mcp` serves the verb catalogue as MCP tools
  over stdio (JSON-RPC 2.0, protocol `2024-11-05`, no external MCP crate),
  with generated input schemas and an `instructions` payload for chat
  clients. Fourteen skill documents ship with the CLI (`xtalforge skill
  path|list|show|install`) and are published as the automation guide. Calls
  run under the standard size limits; cancellation is process-level and the
  window proxy is out of scope, both recorded in
  `docs/algorithms/agent.md` section 11.
- Phase 8 Task 8.1: the `xtalforge-agent` crate: one verb catalogue shared by
  the Rust, CLI, Python and WASM surfaces (22 verbs), a stateful session whose
  mutations use `Origin::Agent`, inspection and diagnostics (overlap,
  occupancy, charge, dangling and under-coordinated atoms, unusual
  coordination, symmetry), command-log change bursts, typed JSON answers and a
  pure-Rust orthographic renderer to SVG and PNG. CLI `capabilities`, `render`
  and `agent`; Python `AgentSession`, `agent_run`, `agent_capabilities`,
  `agent_verbs`; WASM `AgentSession`, `agent_run`, `agent_capabilities`,
  `agent_verbs`. The WASM size budget moves from 3648 to 3840 KiB to carry the
  new exported surface (3775 KiB).
- Phase 0 Task 0.9: external validation suite. EQeq is compared with the
  authors' program on the COD MOF-5 cell (424 charges within 1e-3 e), UFF with
  sci-form on methane and stretched water (within 1e-4 kcal/mol), and the
  DFTB+ parser with a recorded Si SCC output. `docs/algorithms/external-validation.md`
  records the bundled sources, their licences and the data sets still to add.
- Phase 5 Task 5.6: bundle the full RCSR 2019-06-01 snapshot in `data/rcsr/`
  and identify nets by coordination sequence and point symbol against all
  2,931 entries. `RcsrIndex::from_embedded()` returns `RcsrIdentification`
  with the unique name, an ambiguous set, or the nearest candidates; the
  2,909 keyed entries are validated against their canonical keys at index
  build time. The CGD reader now accepts both RCSR edge dialects.
- Phase 6 Task 6.8: the disordered-carbon recipe builder: convolution surface
  around a periodic net, split/collapse/flip remesh with tangential relaxation
  and projection, ribbon paths over the triangle graph, a three-coordinate
  dual and H/F/O edge termination. `CarbonBuild` reports density, ratios,
  ring census, mean C-C, pieces and periodicity; CLI `build carbon`, Python
  `build_carbon`, WASM `build_carbon_recipe_info`.
- Phase 7 Task 7.10.1: every leading-cell row now carries `space_groups`, the
  candidates whose general-position systematic absences every indexed
  reflection obeys. The screen enumerates the cell's crystal system, evaluates
  the structure factor of two generic points per reflection and ranks by
  group order; CLI, Python and WASM expose the candidates.
- Phase 7 Task 7.10.1: the automatic table now ranks extinction classes by a
  Le Bail BIC and Pawley-fits every leading (cell, class), as the reference
  does. A row carries `cell_rank`, `class_rank`, `class_symbol`, `delta_bic`
  and the groups that share the class; the 1 % Rwp tie rule orders the table.
- Phase 4 Task 4.9: validate the DFTB+ energy, force, stress and population
  parser against the recorded `si_scc_detailed.out` fixture. The xTB GFN
  methods remain available in-process through `sci-form` (Task 4.10).
- Phase 1 Task 1.12: `rings_explicit` and `ring_counts_explicit` census a
  builder's stored bonds without distance perception.

### Added

- Phase 4 Task 4.10: link the published MIT crate `sci-form` 2.0.0 behind the
  optional `sci-form` feature and implement `Calculator` for GFN0, GFN1 and
  GFN2-xTB. The methods are molecular only (a space-group structure is
  refused), GFN2 returns central-difference forces, and GFN0/GFN1 refuse
  `energy_forces`. The registry lists `gfn0`, `gfn1` and `gfn2`.

### Fixed

- Phase 5 Task 5.4: order the four crossings of a marching-tetrahedra 2-2 split around their quadrilateral. The fan taken in the generation order crossed itself, leaving non-manifold edges and a surface that was not watertight.
- Phase 7 Task 7.6.3: Le Bail extraction returns intensity esds from the
  profile normal matrix, plus Rwp and the reduced chi-squared; the CLI report
  includes them.
- Phase 7 Task 7.10.1: the automatic run fits a Pawley model of every leading
  indexing candidate and returns a table sorted by Pawley Rwp, with the cell
  esds; CLI, Python and WASM expose the table.
- Phase 7 Task 7.8: run the Rietveld refinement in McCusker order
  (analytic scale/background, zero shift and free cell numbers, width, then
  Wyckoff coordinates, isotropic ADPs, occupancies and March-Dollase texture)
  with a bounded direct search per stage, covariance-based parameter esds and
  the `stages` list. Coordinates move only along the Wyckoff null space
  (`free_directions`), the metric-family cell ties are restored after every
  move, and the copper K alpha doublet can be placed. A rutile golden pattern
  from Crystal-Builder validates the recovered position, cell and zero shift.
- Phase 7 Task 7.6.2: add the Pawley fit with one intensity per reflection,
  exact linear covariance and intensity esds, free cell numbers, zero shift and
  size/strain width model, R-factors and chi-squared; a Python-generated golden
  pattern validates the recovery.
- Phase 7 Task 7.10: the automatic run indexes the five metric families and
  adds a Pawley step of the indexed cell; Python `powder_pawley` and WASM
  `powder_pawley_info` expose the fit.
- Phase 7 Task 7.5.1/7.5.2: add general metric-family indexing (cubic,
  tetragonal, hexagonal, orthorhombic, monoclinic) with cell refinement, de
  Wolff M20, Smith-Snyder F_N and a coverage-ranked table; Python
  `powder_index`, WASM `powder_index_info` and `powder index --general`.
- Phase 7 Task 7.3.1: add the SNIP background envelope, per-line Gaussian plus
  linear background fitting and `fit_peaks`, with `--background` and
  `--refine-peaks` on the CLI.
- Phase 1 Task 1.15.4: map a non-P1 `_geom_bond` row from its site labels,
  operation code and image to P1 contacts (MIL53 matches the 36 golden
  contacts), collapsing symmetry-equivalent images by their minimum-image
  vector. Unmatched records annotate nothing instead of inventing an edge.
- Phase 1 Task 1.15.4: warn when a CIF operation loop's count disagrees with
  the named space group.
- Phase 3 Task 3.6.3: add LAMMPS text dump (element column or type map,
  orthogonal/triclinic, Cartesian/scaled coordinates) and DFTB+ `geo_end`
  readers to the trajectory dispatcher.
- Phase 1 Task 1.15.4: write non-P1 explicit bonds back as a validated
  P1-index CIF loop and compare the full symmetry-operation set with the named
  space group, not only its count.
- Phase 4 Task 4.7: choose overlapping disorder components from the declared
  CIF formula and cell charge, make the planner graph-aware, add hydrogen
  filling, the close-contact list, the prepared-structure undoable command
  path and their tests.
- Phase 4 Task 4.9.2/4.9.3: wire `DftbCalculator` and `XtbCalculator` to the
  runner, parse `detailed.out`/xTB stdout, validate force counts and support
  timeout, cancellation and scratch inspection.
- Phase 4 Task 4.9.1: add the scratch-folder process runner with wall-clock
  timeout, cancellation, capped stdout/stderr logs, relative input files and
  simulated-executable tests.
- Phase 4 Task 4.7: add duplicate merging, disorder-component choice, solvent
  removal, charge-balance reporting and the prepared-sample golden sanity
  pass; `PrepareReport` now returns the prepared structure.
- Phase 4 Task 4.8.3: add supercell force constants, shortest-image folding,
  the acoustic sum rule, a Monkhorst-Pack q-mesh, Gaussian phonon DOS and a
  phonopy spring-model golden comparison. An explicit `q_path` samples a band
  path.

### Changed

- The workspace version is `1.0.0-rc.1`; the facade now forwards `sci-form`
  to `xtalforge-ff` and `xtalforge-agent` instead of declaring a no-op.
- The agent crate joins the published set and the crates.io publication order
  (after the domain crates, before the facade).
- The WASM release budget is 3840 KiB (3767 KiB measured).
- Python wheels are built for manylinux/musllinux (x86_64, aarch64), macOS
  (x86_64, arm64) and Windows (x86_64), plus an sdist.

## [0.0.3] - 2026-11-09

### Changed

- Phase 1 Task 1.11.1/1.11.5: perceive bonds with the reference defaults
  (`scale = 1.15`, metal-metal pairs forbidden) and validate the full golden
  corpus: every available bond set and coordination number matches
  Crystal-Builder after P1 atom mapping.
- Phase 1 Task 1.6/1.15: expand each site on its own duplicate grid, so
  disorder components at the same position both survive, and resolve a CIF
  Hall/H-M symbol into operations when the file omits the operation loop.
- Phase 1 Task 1.12: replace the chordless-cycle scan with the periodic
  Franzblau walk, expose `Ring::path`/`ring_paths` with lattice images on all
  four surfaces, and validate counts and paths against the golden corpus.
- Phase 1 Task 1.15.4: round-trip Uij (matched by label), disorder
  group/assembly, the oxidation-number charge fallback and the explicit-bond
  loop; split the CIF writer and structure extraction under `cif/`.
- Phase 3 Task 3.6.2/3.6.3: add lazy `XyzIndex` frame access and the VASP
  XDATCAR reader with XYZ/XDATCAR detection in the CLI.

## [0.0.2] - 2026-11-09

### Changed

- Phase 1 Task 1.10.1/1.10.2: replace the direct periodic pair scan with a
  linked-cell index in fractional space and exact image enumeration, add the
  10^3/10^4/10^5-atom benchmark target and compare it with Crystal-Builder.
- Phase 1 Task 1.10.2: P1 expansion now deduplicates through a fractional
  grid, removing the quadratic scan that dominated large structures.
- Phase 1 Task 1.7.1: supercell boundary duplicates use the same fractional
  grid, cutting the 2x2x2 MOF-5 build from 37.5 ms to 5.5 ms.

### Fixed

- Rename the Linux desktop entry to the reverse-DNS component ID so
  `appimagetool` finds the AppStream metadata; the AppImage build no longer
  reports the missing-metadata warning, and the `.deb`/`.rpm` payloads carry
  the matching desktop ID.

## [0.0.1] - 2026-11-08

### Changed

- Refresh the documentation against the implemented Phase 1-7 surface: the
  README status, guide, API pages, algorithm pages, validation table, benchmark
  notes, third-party attribution and roadmap current-status/gap list.
- Record the remaining documented subsets (neighbour acceleration, phonon
  q-mesh, preparation steps, general indexing and figures of merit, powder
  profile simplifications) in `docs/roadmap/index.md`.

### Fixed

- Upgrade `zip` to 9.4.2, clearing RUSTSEC-2026-0367, RUSTSEC-2026-0368,
  RUSTSEC-2026-0369 and RUSTSEC-2026-0429.
- Fix the rustdoc intra-doc links that failed `cargo doc -D warnings`.
- Expose C20, twists, ribbons, ZTC/Schwarz P surfaces and polymers in the CLI,
  Python and WASM, closing the Phase 6 surface-parity gaps; add regression
  tests for each surface.

### Added

- Phase 6 Task 6.1/6.5/6.7/6.8/6.9: SMILES 3D embedding, metal coordination,
  the sketch model and SMILES writer, commensurate twists, C20/C60 face
  spirals, gyroid/Schwarz P carbon surfaces and polymer chain packing.
- Phase 7 Task 7.1-7.11: the rietx inventory and acceptance metrics, the
  instrument model, whole-range and structural least-squares refinement,
  free cell parameters and extinction symbols, the combined objective, the
  automatic powder run, and the CLI/Python/WASM surfaces.
- Phase 6 Task 6.11-6.16: the `xtalforge-mof` crate with six topologies,
  eight blocks, framework assembly, rods, layers, merged nets, decoration,
  invented linkers and pore-space partition.
- Phase 6 Task 6.17: `mof` CLI commands, Python/WASM catalogues and builder,
  and the MOF API page.
- Phase 4 Task 4.3.3: native EEQ-style charges.
- Phase 4 Task 4.6: hydrogen placement.
- Phase 4 Task 4.7: the preparation pipeline and report.
- Phase 4 Task 4.9: engine probes plus DFTB+, xTB and ORCA input writers and
  output parsers.
- Phase 4 Task 4.10: the sci-form adapter contract and capability limits.
- Phase 4 Task 4.12: `ff` CLI commands, Python/WASM force-field surfaces and
  the algorithm pages.
- Phase 3 Task 3.7: the `.xtalproj` ZIP container with independent
  `format_version`, readable parts and a newer-version gate.
- Phase 3 Task 3.8.2: `symmetry`, `pxrd` and `uff` parameter presets shared by
  the CLI, Python and WASM schemas.
- Phase 3 Task 3.10.7: `SetCharges`, `Interpenetrate` and
  `MarkConnectionPoints` commands.
- Phase 3 Task 3.12.3: in-memory workspace archives for WASM and on-disk
  workspace binding for Python.
- Phase 3 Task 3.16: `formats`, `params`, `project`, `trajectory` and `script`
  CLI commands; Python `Document`/project/workspace bindings; WASM
  `WasmDocument` plus project and workspace exports; the editor demo.
- Phase 4 Task 4.8: Gamma-point Hessian, vibrational modes, IR spectrum,
  Gamma-point phonons, harmonic/ideal-gas thermochemistry and the
  quasi-harmonic free-energy scan.
- Phase 4 Task 4.3-4.5: QEq/EQeq charges, per-site charges, Ewald energy and
  forces, FIRE/L-BFGS optimization (P1/asymmetric, optional cell), equations of
  state and relaxed scans.
- Phase 4 Task 4.1/4.2: Calculator API, registry, run records and the native
  UFF/UFF4MOF engine with analytic gradients.
- Phase 5 Task 5.1-5.3: calculated PXRD with radiation, reflections,
  structure factors, LP and profiles; periodic distance grids and porosity.
- Phase 6 Task 6.5/6.6: graphene sheets/stacks and nanotube roll-up builders.
- Phase 3: format registry with capabilities/loss warnings, atomic writes,
  pymatgen JSON/CSSR/GEN/LAMMPS/SHELX/PDB, CGD nets, Grid3/cube/XY,
  trajectories, typed parameters, commands/document with undo, selection and
  tracking, workspace/modules, view data, colormaps and ASCII STL.
- Phase 3 Task 3.1-3.3: the format registry with capabilities and loss
  warnings, atomic writes, and pymatgen JSON, CSSR and DFTB+ GEN readers and
  writers.

- Phase 2 Task 2.8: layer-group detection for slabs, experimental collinear
  magnetic groups and molecular point groups.
- Phase 2 Task 2.10.2-2.10.4: Bravais classification, ASE-derived special
  points and band paths in the user's reciprocal basis.
- Phase 2 Task 2.3.5: change of setting by Hall number.

- Project bootstrap: `AGENTS.md` rules and versioning policy, roadmap (phases 0
  to 8, verified against the Crystal-Builder, sci-form and moyo sources),
  rule-check script, and VitePress documentation scaffold.
- Cargo workspace (Task 0.1.1) with `xtalforge-core`, `xtalforge-symmetry`,
  `xtalforge-io`, the facade `xtalforge`, `xtalforge-cli`, `xtalforge-python`
  and `xtalforge-wasm`; shared versions for `nalgebra`, `serde`, `thiserror`,
  `rayon`, `moyo` and `flate2`.
- Toolchain, formatting and lint configuration (Task 0.1.2):
  `rust-toolchain.toml`, `rustfmt.toml` and the workspace lints for unsafe
  code, missing docs, warnings and panic-prone patterns.
- Repository hygiene (Task 0.1.3): `.editorconfig` and `deny.toml` with the
  license allow list, advisory checks, duplicate-version ban and native-build
  bans.
- Facade crate (Task 0.1.4) with stable `core`, `symmetry` and `io` module
  names, a prelude, and the `parallel`, `sci-form`, `ml`, `external` and
  `mof-data` features documented in the crate and in the guide.
- Contributor guide (Task 0.1.5) and the Cargo features guide.
- Rule-check self-test (Task 0.2.1): positive and negative fixtures and a
  runner covering the 500-line boundary and the ban on warning-suppression
  attributes.
- Optional Git hook (Task 0.2.2): `scripts/install-hooks.sh` and a pre-commit
  hook running the rules, formatting and clippy on touched crates.
- CI workflow for the repository rules and their self-test (Task 0.2.4),
  plus blocking formatting and clippy jobs with warnings denied.
- Data bundle loader (Task 0.2.3): `xtalforge_core::data` with embedded gzip
  bundles, SHA-256 verification of the decompressed payload, once-only
  decompression and JSON decoding through `OnceLock`, and lazy external
  bundles for WASM and large databases.
- Data policy page and the `data/` directory convention, including the gzip
  fixture and checksum tests for the loader.
- moyo audit (Task 0.3): requirements matrix, gap decisions, eight-structure
  spglib comparison at four tolerances, wasm/pyo3 build check, and the report
  in `docs/algorithms/symmetry-backend.md`.
- sci-form reuse audit (Task 0.4): verified inventory, port quality gate,
  overlap decisions and the `sci-form` feature policy in
  `docs/algorithms/sci-form-reuse.md`.
- Hello-world slice (Task 0.5): `version()` and `cell_volume()` in the Rust
  API, CLI, Python wheel and WASM package; shared vectors, API pages, parity
  check, binding architecture and error mapping.
- Version and release tooling (Task 0.6): `scripts/sync-version.sh` with a
  self-test, agent-version check, pull request template and release workflow.
- Documentation site (Task 0.7): edit links, search, repository link, API and
  algorithm pages, four-surface code groups, KaTeX, and an offline cell-volume
  WASM demo.
- CI workflows (Task 0.8): Rust matrix, Python, WASM, docs, caching and path
  filters, plus the existing rules job.
- Golden-data oracle (Task 0.9): curated `tests/corpus/` with provenance,
  Phase 1 generator and data, Crystal-Builder test-data inventory,
  `xtalforge-testkit` and the regeneration policy.
- Dependency replacement map (Task 0.10): import survey, replacement
  decisions and license status for every Python dependency.
- Mandatory test layout (AGENTS.md section 2.2): Rust tests live in
  `crates/<crate>/tests/`, independent of the source files.
- Phase 1 Task 1.1: periodic table, deuterium and dummy species, Pyykko radii,
  symbol parsing, `element_info` in Rust, CLI, Python and WASM, the generated
  API table and the shared element vectors.
- Phase 1 Task 1.2: `Lattice` with matrix rows, standard orientation,
  parameters, volume, metric tensor, reciprocal cells, d-spacing and plane
  normals, coordinate conversions, wrapping, exact minimum-image search,
  transforms, strain, volume scaling and validation; `cell --params` in the
  CLI and `lattice_info`/`lattice_minimum_image` in Python and WASM.
- Phase 1 Task 1.3: the limits model with Standard/Generous/WarnOnly
  profiles, soft and hard verdicts, drawn/supercell/grid/phonon/Hessian
  estimates, `Error::LimitExceeded`, and `limits_bounds`/`limits_check` in
  Rust, Python and WASM.
- Phase 1 Task 1.4: `Site` (label, canonical element, occupancy, Uiso/Uij,
  charge, disorder group, props), `Structure`/`StructureBuilder`, molecule in
  a padded box, formula/mass/density/charge properties, the `info` CLI bridge
  and `structure_info` in Python and WASM.
- Phase 1 Task 1.5: `StructureDocument` with `SCHEMA_VERSION`, strict
  top-level fields, version checks and a versioned fixture.
- Phase 1 Task 1.6: `SymOp` parsing/printing/composition/inversion and
  `P1Cell`/`P1Atom` expansion with site/operation/lattice provenance and
  special-position deduplication.
- Phase 1 Task 1.7: diagonal and general supercells as P1, origin shifts,
  metadata/site-property preservation and the supercell limit check.
- Phase 1 Task 1.8: surface bases for arbitrary Miller planes, slab
  construction with layers, vacuum and P1 output, and plane angles.
- Phase 1 Task 1.9: finite-cell images, Cartesian point transforms, plane
  fitting/alignment and displacement ellipsoids.
- Phase 1 Task 1.10: periodic neighbor search with images, distances and
  deterministic ordering; `neighbors` and `neighbors_of`.
- Phase 1 Task 1.11.1/1.11.4: distance-based bond perception with covalent
  radii, dummy exclusion, bond images and the connectivity graph.

### Changed

- License is now `MIT OR Apache-2.0` (confirmed by the maintainer,
  Task 0.1.3), replacing the initial MIT-only `LICENSE` with `LICENSE-MIT` and
  `LICENSE-APACHE`.
- The English-only rule is retired (maintainer decision, 2026-11-08). The
  language checker, allow list, Spanish fixtures and commit-msg hook were
  removed; no language check runs in CI.
- Workspace lints deny warnings and missing docs. `scripts/check-rules.sh`
  rejects `allow`/`expect` attributes for dead code, unused lints and warnings.
- Commit discipline adopted (AGENTS.md section 2.1): one directory per commit,
  `feat(<scope>):` or `ref(<scope>):` subjects, and the completed tasks listed
  from hardest to easiest in the body. The optional pre-commit and commit-msg
  hooks enforce the directory scope and the message format.
- Workspace `unsafe_code` changed from `forbid` to `deny` so the pyo3 binding
  crate can relax it locally with a comment, as the roadmap allows.
- GitHub Actions workflows are committed but disabled at repository level by
  maintainer instruction; they have not run yet.
