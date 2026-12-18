# Diffraction model: profiles, radiation and single crystals

This page records the Phase 14 model shared by PXRD, Le Bail, Pawley,
Rietveld and the single-crystal helpers.

## Peak shape

The Gaussian full width at half maximum follows Caglioti's polynomial in
`tan(theta)`:

```text
FWHM_G(2 theta) = sqrt(U tan^2 theta + V tan theta + W)
```

A Lorentzian width is either constant (`FWHM_L`) or follows the same
polynomial with its own `U, V, W`. The pseudo-Voigt is the area-preserving
mixture

```text
pV(x) = eta L(x) + (1 - eta) G(x),      0 <= eta <= 1
```

with `x = 2 theta - 2 theta_Bragg`. TCH splits the Lorentzian into a size term
(`1 / cos theta`) and a strain term (`tan theta`). Its total width is
`Gamma = (Gamma_G^5 + 2.69269 Gamma_G^4 Gamma_L + ... + Gamma_L^5)^(1/5)`
and its mixing uses `r = Gamma_L / Gamma` in
`eta = 1.36603 r - 0.47719 r^2 + 0.11116 r^3`, matching GSAS-II's `PSVOIGT`.
Every profile is normalised to unit area; the default remains the Gaussian
used in `1.6.0`.

The GSAS-II-compatible evaluators are `pseudo_voigt_value(delta, sigma,
gamma)`, `fcj_voigt_value(center, x, sigma, gamma, shl)` and
`Tch::value(center, x)`, all with `sigma` as the Gaussian standard deviation
in degrees, `gamma` as the Lorentzian FWHM in degrees and values per degree.
`Tch::width` returns the GSAS-II total FWHM and mixing, and `Tch::value`
samples the corresponding TCH pseudo-Voigt. These functions implement
GSAS-II's `PSVOIGT`/`PSVFCJO` equations and its Gauss-Legendre FCJ
convolution in double precision.

## Asymmetry and polarisation

The Finger-Cox-Jephcoat correction models axial divergence with the sample
height, detector height and diffractometer radius. `fcj_voigt_value` evaluates
the exact GSAS-II convolution with `shl = S/L + H/L` (`S/L = H/L = shl/2`)
point by point. `InstrumentProfile` keeps its lightweight multiplicative
tail (`FcjAsymmetry::factor`) for compatibility with the existing sampled
pattern API; that approximation has the right sign and angle growth but is
not the published convolution. The monochromator polarisation enters the
Lorentz-polarisation factor:

```text
LP = (1 + cos^2 2 theta) / (sin^2 theta cos theta)      (unpolarised)
LP = (1 + cos^2 2 theta cos^2 2 alpha) / ...            (monochromator)
```

## Radiation and scattering lengths

`Radiation` keeps the laboratory wavelengths (Cu, Mo, Co, Fe, Cr, Ag), an
arbitrary X-ray wavelength, a neutron wavelength and an electron wavelength.
X-rays use the International Tables Gaussian form factors; neutrons use the
bound coherent scattering lengths `b_c` (including the negative values for
Mn, H and Ti) and the incoherent cross-section is ignored in the coherent
pattern. Electron diffraction uses the electron scattering factor at the
requested accelerating voltage.

## Anisotropic displacement

The Debye-Waller factor is

```text
T(hkl) = exp(-2 pi^2 sum_ij h_i h_j a_i^* a_j^* U_ij)
```

with `U_ij` in Angstrom squared and `a_i^*` the reciprocal cell lengths
(`|a*|, |b*|, |c*|`, not the full reciprocal metric). The dimensionless
tensor `U*_ij = a_i^* a_j^* U_ij` is projected onto the parent site's
site-symmetry operations and rotated with `R U* R^T` (direct fractional
rotation `R`) to each P1 image, matching cctbx. A site with only `U_iso`
keeps the isotropic form `exp(-8 pi^2 U_iso sin^2 theta / lambda^2)`.
Rietveld, PXRD and the single-crystal structure factors read the same tensor,
and `Structure::as_p1` stores the projected and rotated CIF tensor on each P1
site.

## Single crystal and HKL

`structure_factors` returns `h, k, l, |F|, F_real, F_imag, phase, d` for every
reflection in a `d` range. `write_hkl` emits the SHELX HKLF 4 fixed-column
layout `3I4,2F8.2` (`h k l F^2 sigma(F^2)`) with the `0 0 0 0.00 0.00`
terminator; `hkl_text` returns the same text. `electron_diffraction` builds
the same reflections with electron form factors and returns the kinematic
intensities.

## Refinable parameters

Le Bail, Pawley and Rietveld option structs carry `eta`, Caglioti `U, V, W`
and the asymmetry parameters. A parameter is refined only when its flag is set;
the old option structs remain valid and keep the `1.6.0` defaults.

## Validation

- Synthetic patterns with a known `U, V, W` recover the widths within 1e-3.
- A pseudo-Voigt with `eta = 1` equals the Lorentzian and `eta = 0` the
  Gaussian within 1e-9.
- The anisotropic Debye-Waller factor matches the CIF reciprocal-length
  expression on a hexagonal cell at 1e-12 relative; in an orthogonal cell a
  diagonal `U_ij` equal to `U_iso` agrees with the isotropic form. Site-symmetry
  projection and image rotation (`R U* R^T`) are frozen on controlled cells.
- Si, NaCl, CaF2, quartz, calcite and corundum structure factors match cctbx
  (IT92 form factors, site-symmetry projection and image rotation) at worst
  7.8e-7 relative amplitude and 2.0e-6 degree phase; the HKLF4 export uses
  28-character fixed columns, the terminator, exact indices and intensities
  read by cctbx's `iotbx.shelx.hklf` reader within 0.005 (1e-4 relative for
  I >= 50).
- Neutron and electron patterns are checked against the bundled constants and
  the analytic two-atom interference.
- GSAS-II v5.11.2 profile functions: pseudo-Voigt values within 5.1e-7
  relative, TCH FWHM/mixing within 2.1e-8 and TCH profile values within 3.9e-7
  relative, and FCJ convolution values match the double-precision GSAS-II
  source implementation at the 1e-6 target (`validation_profiles_gsas.rs`).
  The stock GSAS-II Fortran path is single precision and differs by about
  1e-4 near the FCJ quadrature endpoint, so the FCJ fixture uses the
  documented `CP = DP` build of the same GSAS-II source.
- Calculated PXRD matches GSAS-II 5.11.2 on all 35 materials of the reference
  catalogue at six radiations (210 cases, IT92 form factors and zero
  anomalous dispersion, including CIF isotropic and anisotropic ADPs):
  positions within 5.0e-9 degree after fixture rounding (1e-4 degree
  tolerance), multiplicities exact and normalized intensities within 0.033
  on the 0-100 scale (1e-3 relative tolerance, 0.1 absolute)
  (`validation_pxrd_gsas.rs`). Reflections below 1e-3 of the strongest peak
  are excluded; rounded special-position coordinates leave symmetry-forbidden
  tails below 1e-4 normalized.
- NIST SRM 640f Si (20 archived K-alpha1 patterns) and 660c LaB6 (20 archived
  K-alpha1/K-alpha2 patterns) reproduce certified-cell Bragg positions after
  one fitted zero shift per pattern within 0.0056 and 0.0211 degree at the
  0.025 degree raw-pattern tolerance; the certified cells match Bragg's law
  at 2.8e-14 degree (`validation_pxrd_srm.rs`). The raw patterns include
  specimen displacement, axial-divergence asymmetry and measurement-temperature
  cells, so the certified lattice uncertainty is verified on the cells rather
  than on raw peak centroids.
