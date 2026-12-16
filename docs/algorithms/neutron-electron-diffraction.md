# Neutron and electron diffraction

## Nuclear neutron scattering

The coherent bound scattering length `b` is a constant per isotope/element
from the embedded table (femtometre converted to Angstrom). Unlike X-rays, `b`
does not fall with angle and can be negative (H, Ti, Mn, V), which changes the
phase of the structure factor. The pattern uses the Phase 7 profile model:

- constant-wavelength mode: the 2-theta axis, with the instrument profile;
- time-of-flight mode: `t = 252.78 * L * d` microseconds for path length `L`
  in metres and d-spacing in Angstrom, with the same reflection list mapped to
  the TOF axis.

`NeutronOptions` sets radiation, geometry, path length, probe and the pattern
range. `NeutronPattern` carries the sampled points and the reflections.

## Magnetic neutron scattering

The magnetic structure factor uses the component of the moment perpendicular
to the scattering vector:

```text
F_mag(Q) = r_e gamma/2 * sum_j f_j(Q) (m_j - (m_j . Qhat) Qhat) exp(i Q . r_j)
```

with `r_e gamma/2 = 0.2695` in the conventional units and `f_j(Q)` the
magnetic form factor. The form factor uses the embedded International Tables
C 4.4.5 `<j0>` coefficients for an ion label selected by an integer site
charge; elements without an ion entry fall back to the normalized X-ray
form factor. `magnetic_powder` returns the magnetic pattern;
`with_nuclear(&NeutronPattern)` adds it to the nuclear pattern. A structure
without moments is refused instead of returning zero intensity.

With `domain_average = false` the vector structure factor is projected
perpendicular to `Q`, which is equivalent to the per-atom projection in the
formula above and is the fixed-domain convention used by GSAS-II
`MagStructureFactor2`. With the default `domain_average = true` the simpler
isotropic domain average replaces the squared norm of the vector sum by
`(2/3) (|F_x|^2 + |F_y|^2 + |F_z|^2)`.

`scripts/reference/materials/magnetic_structures.py` generates explicit P1
magnetic cells from the committed COD MnO, NiO and alpha-Fe2O3 structures:
2x2x2 cubic supercells with type-II AFM propagation vector
`k = (1/2, 1/2, 1/2)` and moments along `c` for MnO (5 mu_B Mn2+) and NiO
(2 mu_B Ni2+), and a `k = 0` collinear AFM model with 5 mu_B Fe3+ moments
along `c` in the hexagonal hematite cell. The nonmagnetic oxygen sites stay in
the atom loops without moment rows, so the validation test uses
`allow_missing_moments = true`. `scripts/reference/materials/magnetic_powder_gsas.py`
runs GSAS-II v5.11.2 magnetic-phase simulations at 1.54 A over 5-90 degrees and
records normalized magnetic peaks in
`tests/reference/materials/magnetic_powder_gsas.json`.
`validation_magnetic_powder_gsas.rs` matches every peak on all three cases
with `domain_average = false`: two-theta within 3.6e-14 degrees (tolerance
1e-6), d-spacing within 8.9e-16 A, multiplicities exact, and normalized
intensities within 1.9e-4 relative (tolerance 1e-3).

## Electron diffraction

`zone_axis_pattern` is kinematic SAED:

- the zone axis defines the reciprocal plane;
- electron scattering factors use the Mott-Bethe relation from the X-ray
  form factor, `f_e(s) = 0.023934 (Z - f_x(s)) / s^2`, capped at small `s`;
- spot positions are the in-plane reciprocal vectors, intensities include the
  multiplicity and the Lorentz factor;
- `SaedPattern::image()` rasterises the spots into `SaedImage`, with
  `to_u8` for an 8-bit display buffer.

Dynamical scattering, thickness fringes and Kikuchi lines are out of scope.

## Determinism and data

All three paths sort reflections deterministically and use the shared P1
expansion. The neutron scattering-length table and the magnetic form-factor
table are embedded data with their sources in `THIRD_PARTY.md`; the fixtures
used by the tests include hand-written representative patterns and the
committed pymatgen `NDCalculator` and GSAS-II 5.7.3 reference patterns. The
GSAS-II cross-check (`validation_neutron_gsas.rs`) supplies the same NIST
scattering lengths, zero shift and Uiso = 0 as the P1 fixture, then matches
positions, d-spacings, multiplicities and normalized intensities on NaCl, Si,
CaF2 and LiH.

## Limits

- No absorption, extinction or multiple-scattering correction.
- The magnetic form factor uses the dipole `<j0>` coefficients and the
  `domain_average = true` path is the isotropic 2/3 average; it is not a full
  symmetry-adapted magnetic representation analysis.
- SAED is kinematic and uses a flat Ewald sphere.
