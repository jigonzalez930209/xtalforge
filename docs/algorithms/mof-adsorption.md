# MOF adsorption: force fields, Widom and GCMC

**Tasks 10.4.1-10.4.5.** References: TraPPE (Martin and Siepmann 1998;
Potoff and Siepmann 2001; Chen and Siepmann 2000), RASPA, UFF (Rappe et al.
1992), EQeq (Wilmer et al. 2012).

## Host-guest force field

Framework atoms carry UFF Lennard-Jones parameters (`sigma = x1`,
`epsilon = d1`) and EQeq charges from Task 4.3. Guests are the embedded
TraPPE models: CO2 (three sites, charges +0.70/-0.35), N2 (two N sites
with -0.482 and a central dummy X with +0.964), CH4 (one site), H2 (two H
sites with +0.47 and a central dummy X with -0.94) and SPC/E water (SPC/E
charges and LJ oxygen with the 1.0 A, 109.47 degree geometry). Mixing is
Lorentz-Berthelot:

```
sigma_ij = (sigma_i + sigma_j) / 2
epsilon_ij = sqrt(epsilon_i epsilon_j)
```

The pair energy is `4 epsilon [(sigma/r)^12 - (sigma/r)^6]` plus the Coulomb
term `14.399645 q_i q_j / r` in eV Angstrom. The host-guest energy sums every
guest atom over every periodic image of every host atom inside the 15
Angstrom cutoff; a minimum-image lookup would miss the second and later
copies when the cutoff is wider than the cell's inscribed sphere (as in the
primitive MOF cells). Guest-guest interactions are not part of the infinite-
dilution Widom calculation.

## Widom insertion and Henry coefficient

A seeded SplitMix64 generator draws a uniform fractional position and three
Euler angles per insertion. The dimensionless Henry coefficient is the
average Boltzmann factor

```
H = < exp(-E / kT) >
```

over the samples. The mean energy is the Boltzmann-weighted average, the heat
of adsorption is its negative, and the minimum energy over the samples is
reported as the best binding site. `henry_error` is the block-average standard
error of the Boltzmann factors and `mean_energy_error` is the block error of
the Boltzmann-weighted mean energy (not of the raw, overlap-dominated sample
energies). The result is
deterministic for a seed and independent of thread count because insertion
order is fixed.

## GCMC isotherm

`gcmc_isotherm` is a Metropolis grand-canonical Monte Carlo with detailed
balance (Task 23.2.1). Each step chooses one move:

- **translation** of a random molecule by up to 0.15 Angstrom and a rotation
  by up to 0.25 rad, accepted with `min(1, exp(-dU/kT))`;
- **insertion** at a uniform position and orientation with
  `min(1, f V/(N+1) exp(-dU/kT))`;
- **deletion** of a random molecule with `min(1, N/(f V) exp(-dU/kT))`.

`f` is the ideal-gas fugacity of the pressure (Peng-Robinson is still open),
`V` the cell volume and `dU` the host-guest plus guest-guest Lennard-Jones and
direct Coulomb energy of the move. The first third of the steps equilibrates;
the rest is sampled every `steps/200` and reduced with block averages. The
result reports molecules per cell (`loading`), its standard error, mol/kg,
cm^3 (STP)/g, the mean host-guest energy with its block standard error and
the heat of adsorption (`-mean_energy`). The old pressure-insensitive
estimator remains available as `henry_screening`.

The 2026-12-10 rework changes the measured curve. On HKUST-1 with the native
UFF/EQeq + TraPPE force field, CH4 at 298 K gives 2.3, 13.5 and 26 molecules
per cell at 1, 10 and 100 bar (10,000-50,000 steps, seed 7); CO2 at 323 K
gives 11.8 mol/kg at 1 bar and 14.3 mol/kg at 10 bar. The curve now responds
to pressure. The RASPA 2.0.50 reference for CO2 at 323 K/10 bar is 11.21
mol/kg, so the remaining 28 % is not yet inside the 3-sigma acceptance of
Task 24.9.3: Ewald electrostatics, Peng-Robinson fugacity and the RASPA
charge/force-field convention must land first. Treat the values as a
screening estimate until that task closes.

### Zeo++ comparison

`tests/reference/mof/zeo_pores.json` holds real Zeo++ 0.3 `network -res`
values for five prepared frameworks with the default `radTable`. The
radical Voronoi network (`zeo_pore_geometry`) reproduces `D_i`, `D_f` and
`D_if` on all five within the fixture's 1e-5 A print precision:

| Framework | Zeo `D_i` | xtalforge `di` | Zeo `D_f` | xtalforge `df` | Zeo `D_if` | xtalforge `dif` | worst error |
|---|---|---|---|---|---|---|---|
| HKUST-1 | 13.28663 | 13.28663 | 6.79615 | 6.79615 | 13.28663 | 13.28663 | 1.8e-6 A |
| MOF-5 | 15.06192 | 15.06193 | 8.18352 | 8.18352 | 15.06192 | 15.06193 | 1.4e-5 A |
| ZIF-8 | 11.92105 | 11.92104 | 3.39217 | 3.39217 | 11.92105 | 11.92104 | 6.6e-6 A |
| MOF-74 | 11.56946 | 11.56946 | 10.84217 | 10.84217 | 11.56946 | 11.56946 | 3.9e-6 A |
| UiO-66 | 8.70307 | 8.70307 | 3.82175 | 3.82175 | 8.70307 | 8.70307 | 4.5e-6 A |

The network uses the periodic radical (power) diagram of atom spheres. A
cell vertex is merged with nearby occurrences within 0.02 A and its node
radius is the minimum generating-atom clearance (`distance - radius`);
each polyhedron edge is measured by the minimum distance from its
generating atom centres to the edge segment minus the radius. `D_i` is twice
the largest node radius, `D_f` is twice the maximum bottleneck of a
non-zero lattice cycle (a potential union-find over edges in descending
weight), and `D_if` is twice the largest node radius in a percolating
component at the `D_f` threshold. `PoreOptions::zeo_radii` selects the Zeo++
0.3 `radTable`; with the default van der Waals radii the same fields report
the crystal's own radii.

The `pld`/`pld_voxel` field remains the voxel percolation threshold in 1.x
(from 2.0 `pld` becomes `df`). The grid supplies ASA, accessible volume, void
fraction and channel dimension; `monte_carlo_porosity` adds Zeo++-compatible
`-sa`/`-vol`/`-volpo` estimates beside them. On the same five frameworks plus
the pocket-shell fixture, the worst relative differences from the committed
Zeo++ 0.3 Monte-Carlo fixture (`-sa 10000` per atom, `-vol`/`-volpo` 100000
cell samples) are 0.51 % ASA, 1.21 % AV and 0.59 % POAV (2 % limit). The
probe-inflated radical Voronoi network classifies percolating channels and
isolated pockets, so Monte-Carlo ASA/AV/POAV exclude pocket samples, and its
channel dimensionality matches Zeo++ `-chan 1.2` on all six cases (3 for
HKUST-1, MOF-5, ZIF-8, UiO-66 and pocket-shell; 1 for MOF-74); the standalone
`zeo_channel_dimension` helper matches the same values. The 100-framework
CoRE MOF campaign remains open in Tasks 23.2.4 and 24.9.1.

## Energy grids and RASPA export

`energy_grid` samples the host-guest energy on a periodic grid for binding-site
inspection. `raspa_input` writes a complete RASPA 2.x run directory:
`simulation.input`, a P1 CIF whose `_atom_site_charge` and type symbols match
`pseudo_atoms.def`, `forcefield/local/{force_field.def,
force_field_mixing_rules.def}`, root copies of the force-field files, and
`CO2.def`-style molecule definitions. Every host atom gets its own pseudo type
so the EQeq charges survive; the charge sum is quantised to 1e-5 and the last
value closes it to zero. `force_field.def` contains explicit
Lorentz-Berthelot cross terms for host-host, host-guest and guest-guest pairs,
so RASPA reports no missing interactions. `UnitCells` is chosen from the
perpendicular cell heights so every direction spans at least twice the 15
Angstrom cutoff; this removes RASPA's inappropriate-unit-cell warning without
changing the model.

The export states the same model as the in-tree estimator:
`ChargeMethod CoulombTruncated`, `CutOffVDW`/`CutOffCoulomb` 15 Angstrom,
truncated (unshifted) Lennard-Jones mixing rules, a fixed `RandomSeed`, and
the ideal-gas pressure. `tests/reference/mof/raspa.json` records the
unmodified RASPA 2.0.50 runs on HKUST-1, MOF-5, ZIF-8, MOF-74 and UiO-66 with
CH4 at 298 K and 1 bar. All five exit 0 with zero warnings; the largest
loading/energy differences are 2.34 and 2.32 combined standard errors, inside
the 3-sigma acceptance. `validation_raspa.rs` checks the fixture and the exported settings. Charged
guests still use the direct truncated-Coulomb screening model documented
above; Ewald and Peng-Robinson parity remain open in Tasks 23.2.1-23.2.2 and
24.9.3. The five-framework Widom comparison in Task 24.9.2 uses the same
direct model on both sides: `tests/reference/mof/widom.json` records RASPA
2.0.50 Widom-mode Rosenbluth weights and `<U_gh>_1-<U_h>_0` means and block
errors for CH4, CO2 and N2 on AHOKAJ, AGUWUV, ABAVIJ, ELOFIU and IRISAD01 at
298 K. All 15 runs finish with zero warnings, and `validation_widom.rs`
recomputes the in-tree 50,000-insertion estimates and checks both
observables within 3 combined standard errors (worst 0.622 sigma for the
Henry factor and 2.699 sigma for the mean energy). The charged-probe error
bars are huge because rare close Coulomb contacts dominate the Boltzmann
average; the fixture records them rather than hiding the heavy-tail
uncertainty.

