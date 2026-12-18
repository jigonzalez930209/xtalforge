# Vibrational spectroscopy

## IR from Born charges

The Gamma-point modes give a mass-weighted eigenvector `e_i` per atom and a
frequency. The dipole derivative of a mode is

```text
d mu / dQ = sum_i Z_i^* e_i
```

with `Z_i^*` the Born effective-charge tensor. The intensity is proportional
to `|d mu/dQ|^2`; the existing `IrOptions` Lorentzian broadening turns the
sticks into the spectrum. `BornCharges::neutralised` subtracts the cell-average
charge to enforce the acoustic sum rule. The diagonal `qeq`/`eqeq` constructors
are a documented approximation: they use the scalar charge on the tensor
diagonal, not a finite-difference Born tensor.

## Raman

Raman activities require the derivative of the polarizability. xtalforge does
not ship a polarizability model, so `RamanTensorSet` reads the tensors from an
engine output or a text file. For a mode with tensor `T`, the powder average is

```text
I = (45 alpha^2 + 7 beta^2) / 45 = Tr(T)^2 / 30 + (7/30) sum_ij T_ij^2
```

with `alpha = Tr(T)/3` and
`beta^2 = 1/2[(T_xx-T_yy)^2+(T_yy-T_zz)^2+(T_zz-T_xx)^2]
+ 3(T_xy^2+T_xz^2+T_yz^2)`. Phonopy-Spectroscopy reports
`scalar_average_raman_activity_tensor = 45 alpha^2 + 7 beta^2`, i.e. 45 times
this powder average; the validation test compares that factor explicitly.
`raman_spectrum` broadens the sticks with a Lorentzian. An isotropic tensor
gives `Tr^2/30 + (7/30) Tr^2 = a^2`; a traceless symmetric tensor gives the
documented `7/15` for `diag(1, -1, 0)`. The parser accepts a JSON list of
3x3 matrices or a simple text table.

For the periodic engine path, the mode tensor is obtained from two static
dielectric tensors at `Q = +/- h` as
`T = (V / 4 pi) (eps_+ - eps_-) / (2 h)`; Phonopy-Spectroscopy uses this
definition and the fixture records both the dielectric pairs and its resulting
tensors.

`tests/reference/materials/phonopy_spectroscopy.json` records the reference
values: mass-normalised modes give
`I_km_mol = E2_PER_AMU_TO_KM_PER_MOL * I_phonopy_e2_amu` and
`45 * powder_average(T)` matches the Phonopy-Spectroscopy scalar activity at
1e-12 relative.

## Phonon DOS

`phonon_dos` samples the q-mesh frequencies and sums unit-area Gaussians on the
requested energy grid. The DOS integrates to the number of modes when the grid
covers the full frequency range. `DosOptions` controls the grid, sigma and
normalisation.

## Inelastic neutron scattering

The neutron weight of a mode is `sum_i |b_i|^2 |e_i|^2 / m_i`, with `b_i` the
coherent scattering length and `m_i` the mass. `NeutronWeights` supplies the
lengths; `inelastic_neutron_dos` applies the weight before broadening. This is
the incoherent-limit weighting, not the full coherent dynamical structure
factor; the difference is documented rather than hidden.

## Limits

- No ab-initio Born or Raman tensors; they come from an engine or the QEq/EQeq
  diagonal.
- The powder average assumes randomly oriented crystallites.
- Anharmonicity and mode mixing are not modelled.
