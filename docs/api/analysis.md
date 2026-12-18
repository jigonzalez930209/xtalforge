# Powder patterns and porosity

`xtalforge-analysis` starts with calculated PXRD (Task 5.1) and the periodic
surface-distance grid with porosity numbers (Tasks 5.2/5.3).

## PXRD

The Rust entry point is `calculate_pxrd`; Python exposes `pxrd`, WASM
`pxrd_info` and the CLI `xtalforge pxrd`.

```rust
use xtalforge_analysis::{PxrdOptions, Radiation, calculate_pxrd};

let pattern = calculate_pxrd(&structure, &PxrdOptions {
    radiation: Radiation::CuKa,
    ..PxrdOptions::default()
})?;
```

`Radiation` carries the wavelengths (CuKa, CuKa1, MoKa, CoKa, FeKa, CrKa,
AgKa). `calculate_pxrd` enumerates hkl reflections in the requested 2-theta
range, computes `d = 1/|hkl @ reciprocal|`, structure factors from the P1
atoms, Lorentz-polarization and multiplicity, and samples a Gaussian profile.
`Pattern { points, reflections }` carries the sampled curve and the peak list;
`Reflection { hkl, d, two_theta, multiplicity, intensity }`.

Validation: five corpus materials match pymatgen at 1e-3 degree positions
and 2e-2 normalized intensities; the 35-member reference catalogue matches
GSAS-II 5.11.2 over 210 material/radiation cases at 1e-4 degree, exact
multiplicity and 1e-3 normalized intensity (`validation_pxrd_gsas.rs`), and
the NIST SRM 640f/660c certified cells and 40 archived measured patterns are
checked in `validation_pxrd_srm.rs`. The measured raw-pattern tolerance is
0.025 degree because the archives include specimen-displacement and
profile-asymmetry shifts; certified-cell line positions are exact.

## Pareto front

`pareto_front(points)` returns the indices of the non-dominated `(energy,
residual)` points, minimising both objectives.

## Rietveld phase model

`fit_phase(structure, observed, &RietveldOptions)` simulates the phase from the
structure and PXRD engine, then fits its scale and background, returning
`RietveldPhase { scale, background, rwp, pattern }`. The structural
refinement is `refine_phase(structure, observed, &RietveldOptions,
&RefineOptions)` in the [powder refinement](./powder) page; it runs the
McCusker stages (zero/cell, width, then Wyckoff coordinates, a global isotropic
ADP multiplier, occupancies and texture) and returns
`RefinedPhase { structure, rwp, parameters, parameter_esds, stages, converged,
iterations }`. `free_directions(operations, frac)` is the Wyckoff-allowed
subspace helper.

## Le Bail

`le_bail(structure, observed, &LebailOptions)` subtracts a SNIP background,
partitions the observed intensity among overlapping reflections and iterates
the profile sum, returning
`LebailResult { intensities, positions, pattern, r_factor, rwp, chi_squared,
intensity_esds }`. The esds come from the inverse of the profile normal matrix
scaled by the reduced chi-squared; above 128 reflections only the covariance
diagonal is used. See [Le Bail extraction](../algorithms/lebail.md).

## Indexing

`index_pattern(peaks, wavelength, &IndexingOptions)` searches the cubic,
tetragonal, hexagonal, orthorhombic and monoclinic metric families and returns
`IndexingResult { candidates }`, best first. Each `IndexedCell` carries the
family, the refined `CellMetric { a, b, c, alpha, beta, gamma }`, the indexed
peaks, `completeness`, `mean_error`, the de Wolff `m20`, the Smith-Snyder
`f_n` and the prediction `coverage`. The search is bounded by `max_index`,
`max_volume`, `min_completeness` and `max_evaluations`; orthorhombic and
monoclinic searches try peak-window offsets to skip impurity lines, and the
monoclinic solver separates the zero-cross-term `A, B, C` block from `D`. The
GSAS-II 5.11.2 M20 convention is documented on the algorithm page; GSAS-II
provides no `F_N`, so `F_N` is compared with the independent Smith-Snyder
reference.

`figures_of_merit(&cell, peaks, wavelength, tolerance)` evaluates one cell and
`predict_reflections(&cell, max_q)` / `match_peaks(...)` expose the prediction
and the matching. `index_cubic(peaks, wavelength, max_index, tolerance)` is
the original cubic-only search and keeps returning `CubicIndex`.

`indexing_agreement(peaks, wavelength, &options, relative_tolerance)` compares
the cubic engine with the general winner and returns `IndexingAgreement
{ agree, cubic_a, general_a, delta_a, relative_delta, cubic_completeness,
general_completeness, n_peaks, message }`. It is `agree` when the general
winner is cubic and the two parameters differ by at most the relative
tolerance (default 1 %). The CLI adds it to `powder index --general --json`,
Python exposes `powder_index_agreement` and WASM
`powder_index_agreement_info`.

Run `xtalforge powder index PATTERN --general` for the ranked table. See
[Powder indexing](../algorithms/indexing.md) for the solve, the figures of
merit and the ranking rules.

## Profiles and background

`Profile { kind, center, fwhm, eta, height }` evaluates Gaussian, Lorentzian
and pseudo-Voigt peaks and samples a range. `Background::{Constant, Linear,
Quadratic}` are the background models.

## Least squares

`least_squares(initial, &FitOptions, residuals)` is a Levenberg-Marquardt fit
with finite-difference Jacobians. `FitResult { parameters, residuals,
chi_squared, iterations, converged }` is the result.

## Measured patterns and peaks

`xtalforge_io::read_xy` reads a measured pattern; `find_peaks(&points,
&PeakOptions)` finds local maxima with optional smoothing, a height threshold
and a minimum separation, returning `Peak { two_theta, intensity, fwhm }`.
`PeakOptions` also turns on a SNIP background subtraction
(`background`, `background_window`) and a per-line Gaussian plus linear
background fit (`refine`, `fit_window`). `background_envelope(&points, window)`
returns the SNIP envelope and `fit_peaks(&points, &positions, &options)` fits
named positions, which is what an indexing run wants to refine.

## Nets

`quotient_graph(&CgdEntry, tolerance)` reduces a CGD net to nodes, edges and
lattice shifts; `NetInvariants` reports node/edge counts, cycle rank and
coordination, and `shift_map` groups shifts by node pair. `NetIndex` indexes a CGD file and searches by invariants; `components` finds
connected components (interpenetration candidates) and `interpenetrate` duplicates
a net at a shift. `NetFingerprint` is the periodicity plus the distinct
coordination sequences and point symbols of a quotient graph; `fingerprint`
computes it and `QuotientGraph::from_canonical_key` rebuilds one RCSR minimal
cell from its canonical key. `RcsrIndex::from_embedded()` holds the full
2019-06-01 catalogue (2,931 entries) and `identify` returns a
`RcsrIdentification { fingerprint, names, nearest, nearest_by }`; one name is
unique, several are an ambiguous set, and none gives the nearest candidates.

## Isosurfaces

`isosurface(&Grid3, value)` extracts a `TriangleMesh { vertices, triangles }`
with marching cubes: the classic 256-case triangle table with linear edge
interpolation. Each triangle carries its own three vertices; values equal to
the isovalue count as outside the surface. It rejects grids with fewer than
two samples along an axis. Validated against scikit-image 0.26.0 marching
cubes for area and enclosed volume (Task 24.9.5).

## Porosity report

`porosity_report(structure, radii, spacing, probe_radius)` builds the periodic
distance grid and returns `PorosityReport { probe_radius, spacing,
accessible_volume, probe_occupiable_volume, pov_per_mass, surface_area,
asa_per_mass, percolating_directions, pore_limiting_diameter,
pore_limiting_diameter_voxel, di, df, dif, mc_accessible_surface_area,
mc_asa_per_mass, mc_accessible_volume, mc_probe_occupiable_volume,
mc_pov_per_mass, zeo_channel_dimension }`. The voxel quantities
(`pore_limiting_diameter`, its explicit alias
`pore_limiting_diameter_voxel`, accessible volume, surface area and channel
directions) are grid estimates. `di`, `df` and `dif` are Zeo++ 0.3 `-res`
`D_i` (largest included sphere), `D_f` (largest free sphere) and `D_if`
(included sphere along a free path), computed by
`zeo_pore_geometry(structure, radii)` from the periodic radical Voronoi
network (`ZeoPoreGeometry { di, df, dif }`). A single-atom P1 cell falls back
to the grid estimates. `zeo_channel_dimension(structure, radii, probe_radius)`
returns the Zeo++ `-chan` channel dimensionality (0 to 3) from that network
at the probe threshold. The percolation test is a periodic union-find over the
samples where the probe fits; a direction counts when one component reaches
both opposite faces. `porosity_report`, Python `porosity` and WASM
`porosity_info` return the same fields, and `xtalforge analysis porosity`
prints them. The probe-occupiable volume equals the accessible volume in the
voxel model; the `mc_*` quantities and `zeo_channel_dimension` are the
Zeo++-style Monte-Carlo estimates from
`monte_carlo_porosity(structure, radii, &MonteCarloPorosityOptions)`
(1000 randomized Fibonacci directions per atom, 100000 uniform cell samples,
seed 1 by default; `MonteCarloPorosity { accessible_surface_area,
accessible_volume, probe_occupiable_volume, channel_dimension }`). The probe
radius is also the channel-probe radius; samples in isolated pockets are
excluded from accessible surface and volume. `pore_limiting_diameter`
becomes the Zeo++ value only in 2.0. The 100-framework CoRE campaign remains
open in Task 24.9.1.

## Distance grid

`distance_grid(structure, radii, spacing)` returns a `DistanceGrid` wrapping
`xtalforge_io::grid::Grid3`. The value is the distance to the nearest atom
surface (negative inside an atom), using minimum images. `contact_surface`,
`accessible_volume(probe)`, `pore_volume`, `surface_area`,
`largest_included_diameter` and `pore_diameter(bin_width)` are the porosity
numbers; `PoreSizeBin` is one histogram bin. `default_radii` uses the element
van der Waals radii. `PatternPoint` is the shared measured-pattern point type,
and `ProfileKind` selects Gaussian, Lorentzian or pseudo-Voigt.

All operations return typed errors for non-positive spacing, missing radii or
invalid probe values.

## Zeo++, RCSR and overlays

`run_zeo(structure, &ZeoOptions)` probes `zeo++` and parses its `Channels`
output (`parse_zeo_channels`, `parse_zeo_volume`); without the binary it
returns a typed error. `write_zeo_inputs` writes the CSSR and the network
arguments.

`RcsrIndex::from_embedded()` holds the full 2019-06-01 RCSR catalogue as a
fingerprint index; the full snapshots are in `data/rcsr/` and the index is
regenerated by `examples/build_rcsr_index.rs`. `identify` matches the
coordination-sequence and point-symbol invariants, returns every name that
shares them, and falls back to the nearest candidates; `validate` checks the
index. `QuotientGraph`, `NetEdge`, `NetInvariants`, `NetFingerprint` and
`RcsrEntry` are the net types. `merge_nets`
joins two quotient graphs and `overlay_net` turns one into an `Overlay` with an
`OverlayStyle`; `OverlaySet` collects overlays for a viewer.

`xtalforge analysis {porosity,nets,zeo,overlay}`, Python `porosity`,
`net_invariants`, `zeo_parse` and the WASM equivalents expose the same
operations.

Parity key: `net_contraction`.

## Neutron and electron diffraction

`neutron_powder(structure, &NeutronOptions)` returns a
`NeutronPattern { axis, range, step, points, reflections }` for
`NeutronGeometry::ConstantWavelength { wavelength }` or `TimeOfFlight {
path_length }`. `magnetic_powder(structure, &MagneticOptions)` returns the
magnetic contribution and `with_nuclear(&NeutronPattern)` adds the two.
`zone_axis_pattern(structure, &SaedOptions)` returns a kinematic
`SaedPattern { spots, ... }`; `image()` rasterises it into `SaedImage` with
`to_u8` for a PGM/PNG display. The CLI exposes `analysis neutron` and
`analysis electron` (with `--image`), Python `neutron_powder`,
`magnetic_powder` and `electron_diffraction`, and WASM the `_info` forms.

## Disorder and derivative structures

`disorder_groups`, `disorder_composition`, `disorder_formula` and
`disorder_density` describe partial occupancies; `disorder_scattering_weights`
returns the occupancy-weighted scattering amplitudes. `hnf_supercells` and
`derivative_structures` enumerate symmetry-distinct decorations in
`Occupancy`, `Full` or `Part` labeling mode; `orderings` fixes the rounded
occupancy composition before the Ewald ranking.
`cluster_correlation_vectors` exports pair/triplet/quadruplet correlations for
external fitting. See [Disorder](disorder.md) and the
[enumeration algorithm](../algorithms/disorder-enumeration.md).

Parity keys: `disorder`, `derivative_structures`, `neutron_powder`, `magnetic_powder`, `electron_diffraction`.
