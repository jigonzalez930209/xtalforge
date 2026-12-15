# Machine-learning representations and inference

This page records the Phase 21 algorithms, their conventions and the
validation evidence.

## Crystal graphs

The graph uses the P1 cell in canonical order: atomic number, then fractional
`x`, `y`, `z`, then label. The neighbour list is the exact linked-cell search
of Task 1.10. Every distinct pair contributes two directed edges; a periodic
self-image is listed once per sign, without a reverse duplicate, matching
pymatgen. Each edge stores the lattice image of the target, the Cartesian
vector and the distance. With `max_neighbors = k` the shortest `k` outgoing
edges per node survive and `truncated` is set; distance ties at the cutoff
`k` are broken by `(target, image)` lexicographic order, so the result is
deterministic. `edge_index` is `[source, target]` in the same order as
`edge_vectors` and `distances`.

Python converts the arrays with `crystal_graph_numpy`; WASM returns JSON
arrays for typed-array construction in JavaScript. The detailed fixture
compares Si, NaCl, rutile, ZnO and quartz against pymatgen
`get_all_neighbors` with exact edge sets and images and 1e-9 Angstrom
distances. The campaign fixture covers all 90 corpus and CoRE CIFs at a 4.5 Å
cutoff and matches both pymatgen and ASE `neighbor_list` on the 89 readable
structures; xtalforge and ASE keep zero-length edges between coincident
disordered split sites that pymatgen omits, and the campaign states that
convention.

## SOAP

The power spectrum follows the DScribe/`SOAPGTO` structure:

1. `a_k = linspace(1, r_cut, n_max)`.
2. `alpha_lk = -ln(1e-3 / a_k^l) / a_k^2`.
3. Overlap `S_l[k,k'] = 0.5 Gamma(l + 3/2) (alpha_lk + alpha_lk')^(-l-3/2)`.
4. Löwdin coefficients `beta_l = S_l^{-1/2}` via a Jacobi eigendecomposition.
5. Gaussian density width `eta = 1/(2 sigma^2)`; the convolution forms
   `aOa = -alpha / (1 + (1/eta) alpha)` and
   `bOa = (1/eta)^{3/2} beta (1 + (1/eta) alpha)^{-(l+3/2)}`.
6. Real spherical harmonics through degree five use the DScribe polynomial
   normalisation (`1.5708` for `l=0`, `2.7207` for `l=1`, and the published
   `preCoef` constants for `l=2..5`).
7. Per centre, `p_l[k,k'] = pi^4 sqrt(8/(2l+1)) sum_m c_klm c_k'lm` (the
   `pi^3` factor applies for `l > 1`).

Feature order is `l`, `k`, `k'` with `k <= k'`. `average = true` averages the
power spectrum over centres.

The neighbour search extends `r_cut` by `sigma sqrt(-2 ln 1e-3)`, the radius
at which DScribe's Gaussian density has decayed to the `1e-3` threshold; the
radial basis itself still uses `r_cut`. Periodic images of the centre carry
half weight, which is DScribe's convention for the two equivalent copies of a
self-image.

### Validation

`crates/xtalforge-ml/data/soap_dscribe.json` records a DScribe 2.x run
(`r_cut = 4.0`, `n_max = 3`, `l_max = 2`, `sigma = 0.5`, `periodic = true`,
`average = "off"`, `compression = "off"`) on two carbon atoms in an 8 A cubic
cell. The Rust test compares every feature with the recorded DScribe row; the
tolerance is `5e-4 * max(1, |reference|)`, which covers the last-bit
differences of the independently implemented `pow`/`erf` kernels. The centre
atom is included in the density exactly as DScribe does; that self term is
the `l = 0` constant. A one-atom cubic cell pins the padded neighbour radius
and the half-weighted self-images, and the catalogue campaign covers 68
periodic structures from the test corpus and the CoRE subset.

The fast approximation in `xtalforge_analysis::soap_like_descriptor` remains
available for large screens, but the ML descriptor is the exact one.

## ACSF

G1, G2, G3 and G4 follow DScribe's `acsf.cpp` with the cosine cutoff

```text
fc(r) = 0.5 (cos(pi r / r_cut) + 1) for r < r_cut, else 0
G1_i  = sum_j fc(r_ij)
G2_i  = sum_j exp(-eta (r_ij - r_s)^2) fc(r_ij)
G3_i  = sum_j cos(kappa r_ij) fc(r_ij)
G4_i  = 2 sum_{j<k} (0.5 (1 + lambda cos theta_jik))^zeta
        exp(-eta (r_ij^2 + r_ik^2 + r_jk^2)) fc(r_ij) fc(r_ik) fc(r_jk)
```

The feature layout is one `(G1, G2*, G3*)` block per element followed by one
`G4*` block per element pair. G4 blocks follow DScribe's row-major
upper-triangular order: for sorted element indices `low <= high`, the block is
`high (high + 1) / 2 + low` (DScribe `acsf.cpp`). Periodicity uses the actual
image-shifted neighbour position for each pair, including pairs of two images
of the same atom; the pair list is every unordered pair of neighbour entries,
as in DScribe's cell list. The recorded fixture covers a three-carbon triangle
with `g2 = [[0.5, 0]]` and `g4 = [[0.5, 1, 1]]`; the tests also cover a
one-atom cubic cell and the two-element block order. Every feature matches
within `5e-6`.

## MBTR

`k=2` broadens pair distances with weight one; `k=3` broadens the angle at
every unordered triple, in **degrees**, with weight one. Both use the
DScribe integrated Gaussian: the normal CDF is evaluated at each bin edge and
the difference is divided by the bin width, which preserves the norm on a
coarse grid. The vector concatenates the enabled blocks in element-pair and
element-triple order. Separate grids are allowed for `k=2` and `k=3`.

The recorded fixtures compare the `k=2` distance block and the `k=3` angle
block against DScribe 2.x on a three-carbon triangle; every feature matches
within `5e-6`. The catalogue campaign compares multi-element clusters as well;
DScribe orders element blocks by atomic number, so the campaign maps its
reference columns to the alphabetical `elements` order returned by the API.

## MOF features

RACs use the bond graph from Phase 1. For property `p` and path length `k`,

```text
RAC(p,k) = sum_{i<j, d_ij=k} (p_i - <p>)(p_j - <p>) / N_pairs
```

with `p` in atomic number, Pauling electronegativity, covalent radius and
mass, and `k` in one to three. The pore block is the Phase 10 distance-grid
descriptor vector. The concatenated vector is the MOF screening representation.

## Splits

Random splits shuffle record indices. Composition splits group by the sorted
element counts. Cluster splits use the Phase 9 matcher with the supplied
tolerances. Prototype splits use the space group plus the sorted
`(multiplicity, Wyckoff letter)` signature. Groups are shuffled with the seed
and assigned whole; largest-remainder rounding makes the requested fractions
sum to the dataset size.

## Inference

`PropertyModel` is a linear predictor with optional mean/scale normalization.
`Ensemble` reports mean, standard deviation and member values. With the
`onnx` feature, `OnnxModel` runs a single-input graph with tract and
`OnnxCalculator` differentiates the energy in Cartesian coordinates and in
the six symmetric strain components. Message-passing potentials stay in the
Python bridge.

## Active learning

`select_batch` supports uncertainty, farthest-point and diversity. The loop
runs predict, select, compute and append, renaming appended records so the
identifier stays unique. `active_learning_workflow` emits the same pipeline as
a Phase 16 workflow; its random-search step carries seed zero so the document
is reproducible. ONNX inference is checked against onnxruntime at 1e-6 and
the three selection criteria against a NumPy reference.

## Tests

| Check | Test |
|---|---|
| SOAP layout, periodic self-images and DScribe fixture | `tests/soap.rs` |
| Graph symmetry, images and kNN truncation | `tests/representations.rs` |
| Split determinism and group integrity | `tests/representations.rs` |
| extxyz, JSON and OPTIMADE imports | `tests/representations.rs` |
| ACSF periodic images, block order and DScribe fixture | `tests/descriptors.rs` |
| ACSF/MBTR shape and MOF features | `tests/descriptors.rs` |
| Catalogue and CoRE DScribe campaign | `crates/xtalforge-python/tests/test_descriptor_campaign.py` |
| Linear, ensemble, selection and active loop | `tests/inference.rs` |
| ONNX vs onnxruntime and selection vs NumPy | `crates/xtalforge-python/tests/test_ml_validation.py` |
| Parquet round trip and ONNX error paths | `tests/optional_features.rs` |
