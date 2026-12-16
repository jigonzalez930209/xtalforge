# Charges and electrostatics

## QEq

`qeq_charges(structure, &ChargeOptions)` solves the Rappé-Goddard charge
equilibration. Each element contributes an electronegativity `chi`, a hardness
`J` and a Gaussian screening radius `rad` from the Rappé-Goddard table
(`crates/xtalforge-ff/data/qeq.json`, factual values as distributed in Open
Babel `qeq.txt`); the energy is `sum_i (chi_i Q_i + J_i Q_i^2 / 2) +
sum_{i<j} J_ij(r_ij) Q_i Q_j` with the Gaussian-screened kernel
`J_ij = 14.399645 erf(r / sqrt(rad_i^2 + rad_j^2)) / r` (eV, Angstrom). The
total charge is enforced by a Lagrange multiplier (one KKT system).

The linear system is solved on the P1 cell with a real-space cutoff (default
12 Angstrom, summed over every image inside it, with no Ewald correction). The
truncated sum under-polarises ionic solids; use QEq for molecules and
frameworks, and EQeq or an explicit charge set for ionic crystals. The result
is `Charges { per_atom, total }`. `apply_to` writes the per-site mean over the
images back to the asymmetric unit. Open Babel 3.1.1 returns the
charge-transfer sign (opposite to the partial-charge sign); negating its
output reproduces the kernel to 1.2e-5 e on water, ammonia, methane, H2O2 and
benzene (`validation_charges.rs`). RASPA 2.0.50 does not implement QEq.

## EQeq

`eqeq_charges` keeps the same solver and replaces the parameters with measured
ionisation energies and electron affinities (Wilmer, Kim and Snurr 2012,
`crates/xtalforge-ff/data/eqeq.json`), expanded about the reference charge
centres (Mg 2, V 4, Co 2, Ni 2, Cu 2, Zn 2, Zr 4; zero elsewhere, overridable
through `ChargeOptions::centres`). A dielectric of 1.2 and the reference
Coulomb prefactor `k = 14.4` are the published defaults, used by
`ChargeOptions::eqeq()` and by the CLI, Python and WASM `eqeq` methods. The
periodic Coulomb matrix is converged Ewald plus the reference orbital-overlap
correction. Against the authors' program (`ewald 3 4 10`) on all 18 committed
CoRE MOF 2019 frameworks the worst difference is 2.1e-4 e. As a report only,
the mean absolute difference from the PACMAN DDEC6 charges in those CIFs is
0.464 e for EQeq and 5.152 e for QEq.

## EEQ

`eeq_charges` is EEQ2019 (Caldeweyher et al., J. Chem. Phys. 150, 154122,
2019), ported from sci-form `src/charges_eeq/eeq2019.rs` with the
grimme-lab/multicharge parameters for H to Lr (`crates/xtalforge-ff/data/
eeq2019.json`). In atomic units it solves

```
A_ii = eta_i + sqrt(2/pi) / rad_i
A_ij = sum_images erf(r / sqrt(rad_i^2 + rad_j^2)) / (eps r)
x_i  = -chi_i + kcn_i sqrt(CN_i),   A q = x,   sum q = Q
```

with an erf-counted coordination number (D3 covalent radii, smooth cap at 8,
images within 25 Bohr). The periodic Coulomb matrix uses Ewald summation
(`charges/eeq_ewald.rs`), with `libm` erf/erfc to double precision;
`dielectric = 1` is plain EEQ2019. For water, ammonia, methane, H2O2 and
benzene in a 60 A periodic cell the charges match dftd4 3.6.0's EEQ2019
properties to 2.8e-8 e (`validation_charges.rs`). Before the 2026-11-11 audit
this function reused the QEq table and returned exactly the QEq charges.

## Ewald

![Ewald splitting](/diagrams/ewald-split.svg)


`ewald_energy_forces(structure, &charges, &EwaldOptions)` splits the Coulomb
sum into a real-space part, a reciprocal-space part, a self term and a
neutralising background. The splitting parameter and the cutoffs come from the
requested relative accuracy; the summation order is fixed, so the energy is
deterministic. Forces are the analytic derivative; the test compares them with
finite differences and the energy with a spherical direct sum.

## When to use which

- QEq: fast, neutral organic molecules and a first guess.
- EQeq: frameworks with metals, where measured ionisation energies matter.
- EEQ: EEQ2019 with a periodic Ewald Coulomb matrix.
- Ewald: the periodic electrostatic energy and forces on top of any charge
  model.
