# External validation

The [2026-11-17 validation campaign](/guide/validation-campaign) records the
full archive runs, the real DFTB+/phonopy/MOFid/RASPA cases and the measured
gaps.

The suite has two layers: golden data produced by the reference implementations
that travel with the repository, and external data sets that were produced by a
different program or measured independently. This page records what is used,
under which licence, and what it can and cannot prove.

## Bundled and exercised in CI

| Source | Licence | What it validates | Test |
|---|---|---|---|
| Crystal-Builder corpus (`tests/corpus/`, 72 CIF) | COD CC0 and project models | CIF parsing, P1 expansion, bonds, rings, cell contents | `crates/xtalforge-io/tests/golden_*.rs` |
| COD subset (`tests/corpus/cod/`, 21 CIF) | CC0 | symmetry settings, occupancies, disorder, framework cells | Phase 1 golden corpus |
| RCSR 2019-06-01 (`data/rcsr/`, 2,931 nets) | RCSR terms, bundled with authorisation | net fingerprints and canonical keys | `crates/xtalforge-analysis/tests/rcsr.rs`; index build validates 2,909 keyed entries |
| Crystal-Builder + rietx rutile pattern (`tests/golden/phase-7/rietveld`) | MIT / derived | PXRD, Pawley and Rietveld refinement | `rietveld_golden.rs` |
| Crystal-Builder extinction classes (`tests/golden/phase-7/extinction`) | MIT / derived | class partition and the leading rutile class | `extinction.rs`, `automatic.rs` |
| EQeq authors' program (`scripts/reference/materials/charges.py`) | numbers only, GPL program not copied | EQeq charges on all 18 committed CoRE MOF 2019 frameworks (worst `2.1e-4 e`) and the COD MOF-5 cell | `validation_charges.rs`, `charges.rs` |
| Open Babel 3.1.1.23 QEq and dftd4 3.6.0 EEQ2019 (`tests/reference/materials/charges.json`) | reference outputs only; Open Babel GPL-2.0, dftd4 LGPL-3.0-or-later | QEq on five molecules within `1.2e-5 e` after normalising Open Babel's charge-transfer sign; periodic EEQ on the same five within `2.8e-8 e`; DDEC6 comparison reported (MAE 5.152 e QEq, 0.464 e EQeq) | `crates/xtalforge-ff/tests/validation_charges.rs` |
| sci-form UFF (`sci-form`, MIT) | MIT | UFF total energy on methane and stretched water | `external_validation.rs`, within `1e-4` kcal/mol |
| DFTB+ recorded Si SCC output (`tests/fixtures/dftb`) | MIT / recorded output | energy, forces, stress parser | `external.rs`, energy `-69.2989 eV` |
| Real DFTB+ 25.1 (`mio-1-1`, CC BY-SA 4.0, not redistributed) and xTB 6.8.0 recorded runs (`crates/xtalforge-ff/tests/fixtures/engines/external/engine_runs/`) | engine outputs, derived data only | DFTB+ 25.1 on methane/water/benzene/BDC and xTB 6.8.0 GFN2 on those plus the 8-atom Si cell: engine-raw energies and forces at 1e-12 relative, ASE 3.29.0 `Dftb` at 1e-7 relative, in-process GFN0/GFN1/GFN2 on twenty molecules at 1e-6 Eh | `external_engines.json`, `validation_external_engines.rs` |
| Analytic spring phonon model (`tests/golden/phase-4/phonons`) | project | q-mesh folding and dispersion | `phonons.rs` |
| CoRE MOF 2019 subset (`tests/external/core_mof/`, 18 CIF) | CC BY 4.0 (Zenodo 14184621) | CIF parsing, P1 expansion, cell volume, formula, bonding, porosity and PXRD on charged and mixed-metal frameworks | `crates/xtalforge-io/tests/external_core_mof.rs`, `crates/xtalforge-analysis/tests/external_core_mof.rs` |
| tmQM 2024 subset (`tests/external/tmqm/`, 18 XYZ) | MIT repository licence; citation in that directory's README | XYZ parsing and stoichiometry, perceived metal coordination, UFF/UFF4MOF types and forces for Sc-Ir | `crates/xtalforge-io/tests/external_tmqm.rs`, `crates/xtalforge-ff/tests/external_tmqm.rs` |
| QMOF subset (`tests/external/qmof/`, 14 CIF) | CC BY 4.0 (Figshare 13147324 v18) | CIF parsing, cell volume, density, formula, round-trip and space-group recovery on DFT-relaxed MOFs | `crates/xtalforge-io/tests/external_qmof.rs` |
| NIST CCCBDB Release 22 (`tests/materials/molecules/cccbdb/`, 12 XYZ) | NIST SRD 101; per-molecule reference, DOI and URL in `molecules.json` | experimental molecular geometries (including linear CO2 and HCN) and Schoenflies symbols | `crates/xtalforge-symmetry/tests/validation_molecules.rs`, 12/12 exact vs pymatgen |
| GSAS-II 5.7.3 neutron simulation (`scripts/reference/materials/neutron_powder_gsas.py`) | GSAS-II open-source licence (UChicago Argonne); only derived reflection values are committed | neutron powder positions, d-spacing, multiplicities and normalized intensities for NaCl, Si, CaF2 and LiH, using the shared NIST scattering-length table | `crates/xtalforge-analysis/tests/validation_neutron_gsas.rs`, positions <1e-12 deg and intensities <1e-10 relative |
| GSAS-II v5.11.2 profile engine (`scripts/reference/diffraction/profiles.py`) | GSAS-II open-source licence (UChicago Argonne); only derived profile values are committed | pseudo-Voigt, TCH and FCJ values on point grids at 1e-6 relative; FCJ uses the documented `CP = DP` build of the GSAS-II source because the stock single-precision routine loses about 1e-4 near the axial endpoint | `crates/xtalforge-analysis/tests/validation_profiles_gsas.rs`, worst pseudo-Voigt 5.1e-7, TCH FWHM 2.1e-8, TCH profile 3.9e-7, FCJ at fixture precision |
| GSAS-II v5.11.2 Le Bail/Pawley (`scripts/reference/diffraction/lebail_pawley_gsas.py`) | GSAS-II open-source licence (UChicago Argonne); only derived numbers and generated synthetic CsCl patterns are committed | Le Bail Rwp/intensities and Pawley cell, zero shift, Rwp and intensities on committed synthetic CsCl patterns (FWHM 1.0 degree); measured patterns are not redistributed | `crates/xtalforge-analysis/tests/validation_lebail_pawley_gsas.rs`, worst Le Bail Rwp 0.075 pp and intensities 0.075 esd; Pawley cell 0.017 combined esd, zero 0.023, Rwp 0.0005 pp and intensities 0.058 |
| GSAS-II v5.11.2 magnetic simulation (`scripts/reference/materials/magnetic_powder_gsas.py`) | GSAS-II open-source licence (UChicago Argonne); only derived reflection values and generated explicit P1 magnetic cells are committed, starting from COD CC0 structures | magnetic neutron peaks (2theta, d, multiplicity, normalized intensity) for explicit P1 MnO (type-II AFM `k = 1/2 1/2 1/2`), NiO (same) and alpha-Fe2O3 (`k = 0` model) cells at 1.54 A | `crates/xtalforge-analysis/tests/validation_magnetic_powder_gsas.rs`, positions <3.6e-14 deg, d <8.9e-16 A, multiplicities exact and intensities <1.9e-4 relative |
| GSAS-II v5.11.2 calculated PXRD (`scripts/reference/diffraction/pxrd_gsas.py`) | GSAS-II open-source licence (UChicago Argonne); only derived reflection tables are committed | 35 materials from `tests/materials/materials.json` at Cu K-alpha (weighted K-alpha1/K-alpha2 average), Cu K-alpha1, Mo K-alpha, Co K-alpha, Cr K-alpha and 0.5 A: 210 cases, with isotropic and anisotropic CIF ADPs. IT92 form factors are injected and anomalous dispersion zeroed to compare the same model; the GSAS-II 0.01 A^2 default for missing ADPs is zeroed and label-only CIF atom types resolved. Positions within 5.0e-9 deg (fixture rounding; 1e-4 deg tolerance), multiplicities exact, normalized intensities (0-100) within 0.033 (0.1 tolerance) | `crates/xtalforge-analysis/tests/validation_pxrd_gsas.rs` |
| NIST SRM 640f/660c measured powder patterns (`scripts/reference/materials/srm_patterns.py`) | NIST SRM certificates and data archives: US Government work; raw archives are downloaded on demand and not redistributed, only derived peak positions are committed | 20 archived patterns each for Si (Ge 111 monochromator, K-alpha1) and LaB6 (graphite monochromator, K-alpha1/K-alpha2), Table 1 reflections fitted with split pseudo-Voigt profiles. A single fitted zero shift per pattern brings extracted positions to calculated certified-cell Bragg positions within 0.0056 deg (Si) and 0.0211 deg (LaB6) at the 0.025 deg raw-pattern tolerance; certified-cell positions themselves match Bragg's law at 2.8e-14 deg (1e-4 deg tolerance). NIST raw patterns carry specimen displacement, axial-divergence asymmetry and measurement-temperature cells, so the certified lattice uncertainty is checked on the certified cells, not on raw peak centroids | `crates/xtalforge-analysis/tests/validation_pxrd_srm.rs` |

## Validation campaign (2026-11-17)

These references were executed during the full campaign and are recorded in the
[validation campaign guide](/guide/validation-campaign); they are not part of
the committed CI suite because the programs or archives are not redistributed.

| Source | Licence | What it validates | Result |
|---|---|---|---|
| Full CoRE MOF 2019 v2 | CC BY 4.0 | 19,081 CIF: parsing, formula, cell, density, space group | 0 volume/density differences; the campaign driver records 590 space-group differences at `symprec = 1e-3` and zero regressions |
| Full QMOF v18 | CC BY 4.0 | 20,372 DFT-relaxed CIF: parsing, formula, cell, density, space group | 0 geometry/density differences; 97.8 % space-group agreement with spglib; the campaign driver records 578 space-group differences and zero regressions |
| Full tmQM X1-X3 | MIT | 108,541 XYZ, 7.2 M atoms: parsing and stoichiometry | 0 parse errors, 0 formula mismatches; the campaign driver streams all three files through xtalforge and ASE |
| Seeded COD sample | CC0 | 2,000 CIF from `scripts/reference/campaign/cod_sample.json` | 1,815 fully compared; zero volume differences; 10 density and 7 space-group differences; 756 unsupported/disordered inputs skipped |
| Real DFTB+ 25.1 (`mio-1-1`) | DFTB+ open source | generated HSD/geometry, energy and forces | methane `-87.774977538 eV`, max force `0.015703 eV/A`, matching `detailed.out` |
| Real phonopy 4.10 + UFF | BSD-3-Clause | periodic force constants and Gamma frequencies | diamond Si optical mode `749.212` vs `749.213 cm^-1` |
| MOFid (GPL) | GPL | topology and MOFid/MOFkey on ABAVIJ | external tool `rtl`; xtalforge subset `unknown` (documented gap) |
| RASPA2 2.0.50 | RASPA licence | exported CH4 isotherms on five MOFs and the 2026-11-17 Cu-BTC/CO2 isotherm | five unmodified exports exit 0 with zero warnings and match the in-tree isotherm within 2.34 sigma (loading) and 2.32 sigma (energy); the older Cu-BTC/CO2 campaign remains a screening report |

The CoRE MOF, tmQM and QMOF subsets are the **production data sets** in the
table: the files are unmodified structures from the public archives, with the
archives' own formula, volume, density and stoichiometry used as external
checks. They are 256 KB, 76 KB and 100 KB; the full archives are not
redistributed. QMOF adds a space-group check: four P1 files recover their
tabulated groups at `symprec = 0.01 A`.

The EQeq and UFF comparisons are the two that use a **different program** on
the same coordinates. The rutile tables use Crystal-Builder's powder bridge,
which is the reference behaviour the port follows; the RCSR index uses the
reference canonical keys.

## Considered but not bundled

These are the data sets a wider validation campaign should add. None is in the
repository yet; the licence and the download size must be checked before it is.

| Source | What it would validate | Status |
|---|---|---|
| CoRE MOF 2019/2024 (full archive) | framework porosity, MOF assembly, topology | CC BY 4.0; 19,081 CIFs validated on 2026-11-17 (0 parse/geometry/density differences) but not redistributed |
| tmQM (full release) | transition-metal geometries | MIT repository licence; 108,541 complexes / 7.2 M atoms validated on 2026-11-17, not redistributed |
| QMOF (full archive) | quantum MOF geometries and properties | CC BY 4.0; 20,372 CIFs validated on 2026-11-17, not redistributed |
| Materials Project | structures, phonons, elastic constants | terms page returned 403 and an API key is required; licence not verified, not bundled |
| NIST SRM 640f/660c/676a | PXRD line positions and instrument profiles | NIST Standard Reference Material certificates: US Government work; certified cells and values are recorded in `tests/reference/materials/srm_certificates.json`, and derived peak positions from the 640f/660c archives in `tests/reference/materials/srm_patterns.json`; certificate PDFs and raw archive CIFs are fetched on demand and not redistributed |
| CPD PbSO4 round robin | measured X-ray and neutron Rietveld patterns | GSAS-II open-source licence for the distributed test inputs (UChicago Argonne); IUCr CPD round-robin research data are not redistributed; on-demand URLs in `measured_sources.json` |
| RRUFF quartz, calcite and corundum | measured XRD/Raman references | free for research and non-commercial use; redistribution requires permission; not bundled |
| GSAS-II tutorial data | measured powder patterns | GSAS-II open-source licence (UChicago Argonne); not redistributed; `measured_sources.json` records the tutorial URL |
| NIST ISODB (SRD-205) | HKUST-1, MOF-5, ZIF-8 and UiO-66 CO2/CH4/N2 isotherms | NIST/ARPA-E public database, citation required; not redistributed; API access recorded in `measured_sources.json` |
| IZA framework data | ring sizes, T-atom counts and topology codes | IZA Structure Commission database, free academic access with citation; not redistributed; the simplified LTA/FAU/SOD CIFs remain the compact validation subset |
| MAGNDATA | magnetic structures via download | Bilbao Crystallographic Server free academic access with citation; 46 entries are committed with their citations and the full catalogue is downloaded on demand |
| AMCSD | mineral structures and powder patterns | public-domain status not verified; not bundled |
| Phonopy example cells | phonon dispersions and DOS | BSD-3-Clause; a real phonopy 4.10 run with xtalforge UFF forces was executed on 2026-11-17; no external force-constant reference is bundled |
| DFTB+ test suite | HSD/output coverage | LGPL-3.0 code and CC BY-SA 4.0 docs; not copied; a real DFTB+ 25.1 methane run covers the generated input and parser |
| MOFid | MOFid/MOFkey identity | GPL tool built and run on 2026-11-17; xtalforge's documented subset still differs (see the campaign notes) |
| RASPA2 | GCMC isotherms and Widom insertion | RASPA 2.0.50 built and run on 2026-11-17; exported GCMC and Widom models agree within 3 combined standard errors (Tasks 24.9.2/24.9.4); native GCMC Ewald/Peng-Robinson parity remains open |
| xTB benchmark sets | GFN0/GFN1/GFN2 energies and geometries | licences vary by set; the in-process methods are compared with sci-form instead |

`scripts/reference/materials/measured_sources.py --list` prints the curated
licence/access catalogue and `--download <id>` fetches direct files into
`target/measured/<id>/`; no measured file is committed unless the table says
so. The NIST SRM certified cells and certificate values are committed as
derived facts and checked by `validation_pxrd_srm.rs`.

## What the current suite does not prove

- UFF is compared numerically with sci-form on two small molecules. On CoRE
  MOF and tmQM only the build, typing and finiteness are checked: no published
  UFF energy exists for those structures. The tmQM subset does cover one
  complex for each of 18 metals, Sc through Ir.
- EQeq is compared with the authors' program on all 18 committed CoRE MOF
  2019 frameworks (worst difference `2.1e-4 e`); tmQM's transition-metal
  complexes are not compared with that program because its ionisation table
  stops at Po. QEq matches Open Babel to `1.2e-5 e` on five molecules and EEQ
  matches dftd4 periodic EEQ2019 to `2.8e-8 e`; the DDEC6 differences are
  reported (mean absolute error `5.152 e` for QEq and `0.464 e` for EQeq),
  not treated as a pass/fail oracle because DDEC6 and equilibration charges
  are different models.
- PXRD is checked against GSAS-II on the 35-member catalogue at six
  radiations and against pymatgen/cctbx on five materials (Task 24.5.1).
  The NIST SRM 640f/660c measured archives are validated through derived
  peak positions at the 0.025 degree raw-pattern precision after one zero
  shift per pattern; the archived patterns carry specimen displacement,
  axial-divergence asymmetry and measurement-temperature cells that are not
  part of the certified lattice parameter, so their residuals are not gated
  at the 1e-4 degree certified-cell tolerance. Le Bail and Pawley are
  cross-checked against GSAS-II on committed synthetic CsCl patterns; measured
  patterns for refinement remain with Task 24.5.15.
- Phonons use an analytic spring model and a phonopy golden file from Phase 4;
  the 2026-11-17 run used xtalforge UFF forces with phonopy, not an external
  force-constant reference.
- The external engine **launchers** are exercised in CI with scripted engines
  and recorded real DFTB+ 25.1/xTB 6.8.0 fixtures from Task 24.7.8; the real
  binaries and the `mio` Slater-Koster files are not redistributed, so a live
  binary rerun stays an optional host check. ASE 3.29.0 uses older CODATA
  constants (~8e-9 relative below xtalforge's 2018 values), which is why the
  ASE comparison tolerance is 1e-7 relative while the engine-raw comparison
  stays at 1e-12 relative. `mio` has no Si or Zn parameters, so it covers the
  four CHNO cases while xTB covers all five including the 8-atom Si cell and
  BDC linker fragment.
- The native GCMC is a detailed-balance Metropolis estimator with direct
  truncated Coulomb and Lennard-Jones sums over every periodic image. The
  RASPA export selects the same model and runs unmodified: five prepared MOFs
  with CH4 at 298 K/1 bar match RASPA 2.0.50 within 2.34 sigma (loading) and
  2.32 sigma (energy), with zero warnings (Task 24.9.4,
  `tests/reference/mof/raspa.json`). Ewald electrostatics and
  Peng-Robinson fugacity are still not implemented, so charged-guest isotherm
  parity with RASPA's defaults in Task 24.9.3 remains open. Widom insertion
  is separately checked against RASPA 2.0.50 on five CoRE frameworks for CH4,
  CO2 and N2 with the same direct truncated-Coulomb/LJ model
  (`tests/reference/mof/widom.json`; Task 24.9.2, worst 0.622 sigma Henry
  factor and 2.699 sigma mean energy); Ewald and tail corrections remain open
  in Task 23.2.2.
- MOFid's external run on ABAVIJ gives `rtl` topology and a pyridine
  carboxylate linker; xtalforge's documented subset reports `unknown` and does
  not reproduce that decomposition (Task 23.2.5 / 24.8.4 open). The measured
  sub-set sizes and remaining deviations are collected in the "Known subsets"
  section of `docs/roadmap/index.md`.
