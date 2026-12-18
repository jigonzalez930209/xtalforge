# Defects, orderings and interfaces

**Tasks 9.5.1-9.5.4.** References: pymatgen `analysis.defects` and
`transformations`; Hart and Forcade (2009); Zunger, Wei, Ferreira and
Bernard (1990); Zur and McGill (1984).

## Point defects

A symmetry search of the P1 cell gives the orbits; one representative per
orbit is enough because the other members differ by a symmetry operation.
A vacancy removes the representative, a substitution replaces its element and
an interstitial inserts a species at a candidate position.

Interstitial candidates are the Voronoi vertices of Task 9.3.1, relative to
the central atom. Coincident periodic vertices are coalesced at 1e-3 A,
candidates closer than the minimum clearance to an existing atom are
rejected, and the remaining sites are averaged over single-linkage clusters
with a 0.5 A tolerance. The clustered structures are grouped with the
`pymatgen-analysis-defects` `VoronoiInterstitialGenerator` pseudo-symmetry
rules: `ltol = 0.2`, `stol = 0.3` as the maximum site displacement
normalized by `(V / N)^(1/3)` and `angle_tol = 5` degrees, with one
representative per label in candidate order. Exact host symmetry orbits are
matched once and reused; quartz yields the same four distinct sites as the
reference generator. The defect supercell repeats each lattice vector by
`ceil(min_image / d_i)`, where `d_i` is the interplanar spacing, so the
shortest distance between defect images reaches the requested value.

## Orderings of partial occupancies

A disordered position carries several elements with partial occupancies. The
positions are replicated into the requested supercell and grouped by identical
occupancy composition (the pymatgen `OrderDisorderedStructureTransformation`
grouping). For each group the summed species occupancies are rounded to the
nearest integer; a total more than 0.25 from an integer is rejected, and any
remaining sites become vacancies. The rounded species counts define the
combinations enumerated up to `max_orderings` (vacancies remove their sites
from the ordered cell). The structure matcher of Task 9.1 removes decorations
related by a lattice translation, rotation or origin shift. Each remaining
ordered cell is ranked by the Ewald energy:

```
E = 1/2 sum_ij q_i q_j erfc(alpha r_ij) / r_ij
  + 2 pi / V sum_k exp(-k^2 / 4 alpha^2) / k^2 |S(k)|^2
  - alpha / sqrt(pi) sum_i q_i^2
```

with `S(k) = sum_i q_i exp(i k . r_i)` and the CODATA Coulomb constant
`14.3996454687 eV Angstrom`. The splitting parameter follows the requested
accuracy and real-space cutoff, with `accuracy = 1e-10` and
`real_cutoff = 8 Angstrom` by default. `erfc` is evaluated with `libm`. Site
charges are taken from explicit `Site::charge` values when every element has
one (for example `_atom_site_charge` in a CIF); otherwise the oxidation states
come from the bond-valence report of Task 9.3.3. The cell must be charge
neutral; a non-neutral decoration reports `energy: null` instead of a
meaningless number. On the Na/Ca/Cl ordering fixture the ranked energies match
pymatgen `OrderDisorderedStructureTransformation` in the same order to 1e-8 eV
absolute (observed error about 1e-9 eV).

## Special quasirandom structures

The binary disorder is decorated with a seeded SplitMix64 generator and fixed
species counts. Pair correlations are `xi_s = <sigma_i sigma_j>` with
`sigma = +/-1` for each distance shell; the triplet correlation averages
`sigma_i sigma_j sigma_k` over nearest-neighbor triangles. Simulated annealing
swaps two opposite sites, accepts improvements and, with a decreasing
temperature, some uphill moves. The objective is
`w_pair sum xi_s^2 + w_triplet xi_triplet^2`, whose target is zero.

## Interfaces

Zur-McGill matching follows pymatgen's `ZSLGenerator`. Each pair of in-plane
lattice rows is mapped to an orthonormal 2D frame that preserves lengths,
angles and orientation. Candidate area multiples whose area ratio is within
`area_ratio_tolerance` (0.09 by default, in either direction) are enumerated
up to `max_area` (400 A^2 by default). Supercells use the Hermite form
`[[i, j], [0, n / i]]` for every factor `i` of `n` and `0 <= j < n / i`; the
transformed vectors are reduced with the Zur-McGill algorithm. A pair matches
when both relative length mismatches `|s|/|f| - 1` are within
`length_tolerance` (0.03), the relative angle mismatch is within
`angle_ratio_tolerance` (0.01), and the optional absolute degree cap
`angle_tolerance` holds. Results report the transformation matrices, reduced
vectors, match area, maximum strain and angle mismatch. `max_index = 0`
(default) leaves the transformation entries unbounded; a positive value caps
every entry. The validation fixture compares the complete match sets against
pymatgen on square, strained rectangular, hexagonal graphene/h-BN and tilted
cells.

Stacking places the substrate bottom at height zero, maps film in-plane
fractional coordinates onto the substrate `a` and `b` vectors (applying the
film strain), and starts the film `gap` Angstrom above the highest substrate
atom. The combined `c` length is the substrate thickness plus gap plus film
thickness plus `vacuum`, with the film top exactly `vacuum` below the cell
top. The in-plane `shift` translates the film in substrate fractional
coordinates.
