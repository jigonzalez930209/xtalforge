# Crystal surfaces

**Tasks 9.4.1-9.4.4.** References: pymatgen `core.surface`,
`analysis.wulff`, `analysis.adsorption`; Wulff (1901); Zur and McGill (1984).

## Symmetry-unique Miller indices

The Miller family symmetry is the holohedry of the reciprocal lattice metric,
not the crystal decoration, matching pymatgen's
`get_symmetrically_distinct_miller_indices` for the input cell. The reciprocal
cell is scaled to unit volume, given a single atom at the origin and searched
with symmetry detection. Candidates `(h k l)` up to `max_index` are visited in
ascending pymatgen order (maximum absolute index, absolute sum, then `-h`,
`-k`, `-l`). Reduced triples with a positive first nonzero component are kept
when none of their symmetry images is already selected. The family and
multiplicity include inversion, and the d-spacing follows the reciprocal
metric tensor. The validation fixture covers exact sets and d-spacings for all
35 catalogue materials through index 3.

## Slab terminations

The atomic planes are the fractional heights in the surface basis
(`surface_basis`, Task 1.8), taken modulo one. By default planes within
0.1 Angstrom along the surface normal are merged into one layer by periodic
single-linkage clustering (including across the `0`/`1` boundary), and each
layer takes the circular mean of its heights, matching pymatgen's clustering.
`TerminationOptions::layer_tolerance` overrides the fractional threshold.
Every gap between consecutive layers defines a cut shift at the midpoint;
`make_slab` builds the slab for each shift. A signature over
`(element, z, x, y)` removes cuts that produce the same decoration. A
symmetric slab mirrors every atom across the middle of the film. The net
dipole is `sum q_i z_i` along the surface normal, with the
oxidation states of Task 9.3.3 as charges when available, and a dipole above
`1e-4 e Angstrom` marks a polar surface. The minimal slab for a thickness
uses `ceil(thickness / d_hkl)` layers.

## Wulff construction

For a surface energy `gamma(h k l)`, the facet plane lies at distance
`gamma / |g|` from the origin, where `g` is the reciprocal-lattice vector of
`(h k l)`. The Wulff polyhedron is the intersection of the half-spaces
`n . x <= gamma / |g|` for every direction; a finite set with positive
energies is bounded and contains the origin. The half-space clipper of the
Voronoi module reports the vertices, faces, volume and area. Each facet is
matched to the direction with the largest normal cosine, and its fraction is
the facet area over the total surface area. Lower energies therefore produce
larger facets, as the construction requires.

## Adsorption sites

The one-layer search follows pymatgen's `AdsorbateSiteFinder`. The surface
normal is the cross product of the first two lattice vectors. Atoms within
0.9 Angstrom of the highest normal projection are surface atoms; projected
in-plane duplicates within 0.05 fractional coordinates are removed, keeping
the highest atom. Top sites are those surface atoms. A 5x5 supercell of the
surface layer is projected into an orthonormal frame and triangulated with a
2D Delaunay triangulation. Bridge candidates are the opposite-edge midpoints
of every triangle; hollow candidates are triangle centroids whose three
corners are all acute (`cosine >= 1e-5`). Bridge and hollow candidates keep
fractional `x` and `y` strictly between 1 and 4, are near-deduplicated in
periodic fractional coordinates with `tolerance`, wrapped into the cell and
deduplicated under the slab space group at `symprec = 0.1 Angstrom`. Every
site is then shifted `2` Angstrom along the surface normal. `place_molecule`
translates the molecule centroid to the site plus an offset along the surface
normal and appends its atoms in the slab cell.

When `TerminationOptions::site_layers` is greater than one, the additional
layers use the covalent per-layer path of Task 17.3.2: bridge sites sit
between surface atoms within `1.25 * (r_i + r_j)` covalent radii and hollow
sites at centroids of three pairwise-bonded surface atoms.
