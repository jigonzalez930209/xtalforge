# Force fields

`xtalforge-ff` is the energy-engine layer. `Calculator` answers energy and
forces for a structure; `UffCalculator` is the native Universal Force Field
with UFF4MOF types.

```rust
use xtalforge::ff::{Calculator, CalculatorOptions, UffCalculator};

let calculator = UffCalculator::new(CalculatorOptions::default())?;
let energy = calculator.energy(&structure)?;
let (energy, forces) = calculator.energy_forces(&structure)?;
```

Units at the boundary are eV, eV/Angstrom and GPa; UFF keeps kcal/mol and
Angstrom internally. The calculator builds the P1 topology once per call;
`UffModel` exposes the prepared topology for optimizers that move positions.

`CalculatorRegistry` lists engines and availability through `CalculatorInfo`
(name, label, description, capabilities); `RunRecord { calculator, energy,
n_atoms, converged, steps, notes }` is the serializable run record.
Dummy `X` atoms are excluded from the energy and return a zero force.

The UFF table covers the 218 Rappe/UFF4MOF types; the typer uses element and
bond geometry, with UFF4MOF metal types for framework nodes. Charges, Ewald,
optimizers, vibrations and thermochemistry build on the same `Calculator`
contract and are documented below.

## Public names

The Rust facade, CLI, Python and WASM expose the same operations:
`ff_energy`, `ff_optimize`, `ff_charges`, `ff_vibrations`, `ff_thermo`,
`ff_types`, `ff_ir`, `ff_ir_born` and `ff_selection_rules`. Calculator-based
operations accept a registry name: the CLI flag is `--engine <name>`, Python
and WASM take `engine=` / `engine` with default `uff`, and Rust builds a
calculator with `CalculatorRegistry::build`. The in-process `gfn0`, `gfn1` and
`gfn2` methods are available on every surface when the `sci-form` feature is
compiled (the shipped CLI, Python and full WASM builds enable it); `gfn0` and
`gfn1` return energies only, while `gfn2` also supplies forces. The Born-charge
path is a recorded Python/WASM exception in [the parity matrix](./parity.md).

## Charges

`qeq_charges(structure, &ChargeOptions)`, `eqeq_charges` and `eeq_charges`
solve charge equilibration and return `Charges { per_atom, total }`;
`apply_charges` writes them into the sites. `EwaldOptions` and
`ewald_energy`/`ewald_energy_forces` return an `EwaldResult` and provide the
periodic electrostatic term.
`eeq_charges` is EEQ2019 with the multicharge parameters (H to Lr) and a
coordination-dependent electronegativity; see [charges](../algorithms/charges.md).

## Optimizers

`minimize(calculator, structure, &OptimizeOptions, Minimizer::Fire)` runs FIRE
or L-BFGS over the P1 coordinates (asymmetric mode keeps the asymmetric unit)
and returns `OptimizationResult { structure, energy, max_force, steps,
converged }`. `apply_optimized_geometry` writes the result back. `fit_eos`
fits a Birch-Murnaghan or Murnaghan equation of state from energy-volume
points and returns an `EosFit { v0, e0, b0, b0_prime, rms }`.

## Scans

`ScanCoordinate` and `Constraint` describe a distance/angle/torsion scan; the
driver steps the coordinate and relaxes the rest.

## Vibrations and thermodynamics

`hessian(calculator, structure, &HessianOptions)` builds the Gamma-point
Hessian by central differences of the analytic forces.
`vibrational_modes(&hessian, structure, &HessianOptions)` mass-weights it and
returns `VibrationalModes { frequencies, modes, zero_modes, imaginary }` in
cm^-1.

`ir_spectrum(structure, &modes, &IrOptions)` uses QEq charges and a
finite-difference dipole derivative (documented approximation) and broadens
the sticks into `IrSpectrum { points, peaks }`.

`phonons(...)` uses the primitive-cell Hessian at Gamma. With
`PhononOptions { q_grid, supercell, q_path, dos }` it builds the supercell
force constants, folds them onto the primitive cell, samples a Monkhorst-Pack
mesh or the explicit `q_path` (a band path) and returns `q_points`,
`frequencies` per q-point, the Gamma `modes` and an optional Gaussian-smeared
`PhononDos`. `thermochemistry(&modes, &ThermoOptions)` and
`ideal_gas_thermochemistry` give ZPE, thermal U/H/S/G and Cv; imaginary modes
are excluded and reported. `quasi_harmonic_free_energy(&points, options)`
minimizes `F(V, T) = E(V) + F_vib(V, T)` by a parabola through the best sampled
volume.

## Preparation pipeline

`prepare(&calculator, &structure, &PrepareOptions)` runs the optional cleanup
and force-field stages in order: duplicate merging, graph-aware disorder
choice guided by the declared formula and cell charge, solvent removal,
optional hydrogens, FIRE relaxation, QEq charges,
periodic Ewald, Gamma frequencies, close-contact listing and the charge-balance
check. `PrepareReport` records every step, including skipped ones, the prepared
`structure`, removed-site count, close contacts, energy, total charge, Ewald
energy, frequencies and the optional `ChargeBalance`. Apply the prepared
structure as one undoable edit with `xtalforge_commands::ReplaceStructure`.

## External engines

`probe(EngineKind)` checks a binary by running `--version`; on WASM it reports
`Missing`. `write_dftb_hsd` (with `write_dftb_gen`), `write_xtb_input` and
`write_orca_input` prepare inputs; `parse_dftb_output` and `parse_xtb_output` return an `EngineResult` with the
energy, forces and optional stress. ORCA is input-only and `orca_catalogue` lists the bundled methods.

## Quantum adapter

`quantum::adapter(method)` is the in-process sci-form path for GFN0, GFN1 and
GFN2. Without the `sci-form` feature it returns a typed error that names the
feature; `capabilities` records periodic/forces/stress so no adapter can
silently overclaim. CLI `--engine <gfn0|gfn1|gfn2>`, Python `engine=` and WASM
`engine` arguments select the same calculators on `ff energy`, `ff optimize`,
`ff vibrations`, `ff thermo`, `ff ir`, `ff selection`, `ff prepare` and the
`Structure.ff_energy` method; `ff engines` lists their availability. GFN0 and
GFN1 are energy-only, so force-requiring operations return the typed
"returns an energy only" error unless GFN2 is selected.

## Phase 14 optimizer and MD surface

`OptimizeOptions` gains `cell_freedom: CellFreedom` and `pressure_gpa`.
`CellFreedom` holds selected lengths/angles or the volume while the shape
relaxes; the previous `cell: bool` keeps its meaning. `CancelToken`,
`ProgressEvent` and `RunControl` are accepted by `minimize_with`,
`relaxed_scan_with` and `molecular_dynamics_with` (`ff_optimize` in Python
accepts `progress=` and cancels on `KeyboardInterrupt`); `TrajectoryOptions`
and `Trajectory` stream every accepted step, and `TrajectoryFrame` carries the
structure, energy, forces and optional cell.

`ScanGeometry` and the extended `ScanCoordinate` cover cell parameters and
collective variables in addition to distances, angles and torsions.
`ScanOptions` can checkpoint to disk, and a resumed scan reads the completed
points and continues at the next value.

`Ensemble` is `Nve`, `Langevin`, `NoseHoover` or `Npt`; `MdOptions` carries the
timestep in fs, temperature, friction, thermostat/barostat coupling, seed,
trajectory and `RunControl`. `MdResult` returns the final structure and the
`MdSample` series (energy, temperature, pressure). The same seed reproduces the
same run.

Parity key: `md`.

## IR from Born charges and Raman

`BornCharges` reads Born effective-charge tensors (a text/JSON file, explicit
tensors, or the QEq/EQeq diagonal) and
`ir_spectrum_with_born(structure, modes, born, options)` returns the same
`IrSpectrum` as the fixed-charge path with Lorentzian broadening.
`RamanTensorSet::from_text`/`from_tensors` supplies engine Raman tensors and
`raman_spectrum(modes, tensors, options)` returns the powder-averaged
`RamanSpectrum`. `phonon_dos`, `NeutronWeights` and `inelastic_neutron_dos`
turn a `PhononResult` into a DOS and mode-weighted inelastic-neutron curve.
See [Spectroscopy](spectroscopy.md).

The Born-charge and Raman stick intensities are validated against
Phonopy-Spectroscopy values in
`crates/xtalforge-ff/tests/validation_phonopy_spectroscopy.rs` at 1e-12
relative, after the documented `E2_PER_AMU_TO_KM_PER_MOL` and factor-45
conventions.
