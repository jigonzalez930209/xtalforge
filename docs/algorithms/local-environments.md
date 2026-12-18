# Local environments and chemistry

**Tasks 9.3.1-9.3.4.** References: pymatgen `analysis.local_env`,
`analysis.bond_valence`; O'Keefe and Brese, *JACS* 113 (1991) 3226; ICSD
bond-valence data mining as shipped by pymatgen (MIT).

## Periodic Voronoi

The Voronoi cell of an atom is the intersection of the bisector half-spaces

```
2 (r_j - r_i) . x <= |r_j - r_i|^2
```

for all neighbors within the cutoff, in coordinates relative to the central
atom. The radical (power) variant replaces the bisector by

```
2 (r_j - r_i) . x <= |r_j - r_i|^2 - R_j^2 + R_i^2
```

so `|x - r_i|^2 - R_i^2 <= |x - r_j|^2 - R_j^2` for spheres of radius `R`.
`radical_voronoi` takes one non-negative radius per P1 atom; zero radii
reproduce the ordinary tessellation, and a weighted site whose power cell is
empty keeps a zero-volume placeholder cell so atom indices stay aligned. The
half-spaces are clipped from a large cube face by face
(`xtalforge_core::polyhedron`); every new cap face is ordered around the plane
normal. The volume follows from the signed tetrahedra of the outward faces,
and the solid angle of a face is `area * cos(theta) / d^2`. Face planes are
matched back to the neighbor that produced them by the plane normal and its
offset, so each neighbor carries its area and solid angle even when two
neighbors produce nearly parallel planes and one face is very small. The cutoff must include every face
of the cell; at least twice the longest nearest-neighbor distance is safe.

Task 24.4.2 compares 35 catalogue cells with Voro++ 0.4.5, both ordinary and
radical, on a 7x7x7 cluster of periodic images. Volumes agree within
1e-4 A^3, face areas within 1e-3 A^2 (the Voro++ text output prints six
significant digits) and the summed cell volume with the lattice volume within
1e-9 relative.

## Coordination and shape measures

Five strategies are available:

- `cutoff`: every neighbor within a distance.
- `voronoi`: faces with a solid angle above a threshold.
- `voronoi_exact`: the same tessellation with exact spherical-polygon solid
  angles, used by the pymatgen-compatible comparison. Open cells double their
  cutoff, atom by atom, until the face solid angles cover 4*pi (at most four
  doublings), mirroring pymatgen's search-cutoff growth.
- `crystalnn`: `exp(-(d - d_min)^2 / (2 * 0.3^2)) * Omega / (4*pi) * c / c_max`,
  where `c` is the cation-anion electronegativity factor
  `1 + 3*sqrt(|X_a - X_b| / 3.3)` and `c_max` is the largest factor in the
  shell. Pairs in the same class or without a tabulated electronegativity get
  `c = 1`. This is a documented approximation of pymatgen CrystalNN, not a
  bit-identical port.
- `crystalnn_exact`: the pymatgen-compatible pipeline. The Voronoi faces use
  exact spherical-polygon solid angles, the weight is
  `Omega/Omega_max * Omega/area * (1 + 3*sqrt(|X_a - X_b|/3.3))`, the covalent
  radii define the `+0.5 A` full and `+1.0 A` zero distance cutoffs, weights
  are rounded to three decimals, and the coordination number is the maximum
  of the semicircle-integral bin scores. The campaign uses pymatgen's 7 A
  search cutoff and its per-atom growth. The six L3 materials and all 48
  measured catalogue/CoRE structures match the pymatgen neighbour sets and
  coordination numbers at cutoff 7; four AVIPAX sites differ by 0.002 in the
  rounded weight because the half-space and qhull cells close with slightly
  different boundary planes. The optional `cation_anion` oxidation-state
  filter is not exposed: xtalforge sites carry an optional charge rather than
  pymatgen species, and the default pymatgen configuration leaves it disabled.

Continuous shape measures compare the neighbor vectors with ideal polyhedra
of the same size. Both sets are centred and normalized to unit RMS radius; the
best rotation comes from Kabsch alignment and the vertex correspondence from
the Hungarian algorithm on the squared-distance cost matrix, iterated four
times. The reported value is

```
CShM = 100 * sum |q - p|^2 / sum |p|^2
```

which is zero for the ideal shape. The ideal sets are linear, trigonal planar,
tetrahedral, square planar, trigonal bipyramid, square pyramid, octahedral,
pentagonal bipyramid, cube, square antiprism and icosahedral.

## Bond valence and oxidation states

The bond valence of a pair is

```
v_ij = exp((R_ij - d_ij) / 0.31)
R_ij = r_i + r_j - r_i r_j (sqrt(c_i) - sqrt(c_j))^2 / (c_i r_i + c_j r_j)
```

with the 1991 `r` and `c` parameters. Only pairs where at least one element is
in the O'Keefe electronegative set contribute, and the sign follows the
electronegativity order. The site sum is signed.

Oxidation states use a maximum-a-posteriori search with site resolution,
following pymatgen's `BVAnalyzer`. Symmetry-equivalent P1 sites form one
orbit (`symprec = 0.1 A`), each orbit compares its mean bond-valence sum with
the ICSD Gaussian for every non-zero candidate state and multiplies by the
occurrence prior, and a depth-first search over the orbit states keeps the
combination with the smallest negative log posterior plus
`10 * |total charge|`. A combination may assign different states to different
orbits of one element only when the valence span is at most one, which is what
produces Fe3O4's eight Fe2+ and sixteen Fe3+ sites (average 8/3). The report
keeps one state per site, the most common state and the site-weighted average
per element. Cells that are not neutral are reported, never hidden.

Task 24.4.3 compares per-site BVS with pymatgen on all 35 catalogue materials
(1e-4 v.u.) and site states on the 24 materials where pymatgen finds a
charge-neutral assignment (exact). The remaining eleven (elemental, organic
and some oxide cells) have no pymatgen assignment and are recorded as such;
the BVS comparison still covers them.

## RDF, PDF and fingerprints

The RDF is a pair histogram with the exact ASE bin convention: a distance is
placed in `ceil(d / dr)` and the shell volume is
`4 pi / 3 ((i+1)^3 - i^3) dr^3`. Partial functions use the concentration of
the second element. A moving average can smooth every curve. The running
coordination number integrates `rho g(r)` from zero. A self-image pair
`i == i` contributes one neighbor, not two; before Task 24.4.5 this
double-counted the lattice images in small primitive cells, which made the
RDF of a primitive and a conventional cell disagree by a factor two on the
second shell. Bond angles use all neighbor pairs of every atom.

The fingerprint stores the element fractions, the input cell parameters for
reporting, the cell volume per atom and the smoothed total RDF; its
similarity is `0.4 * composition + 0.2 * volume_per_atom + 0.4 * RDF` cosine
terms. The volume and RDF terms are invariant under the 24.1.2 cell variants
(primitive/conventional, supercell, origin shift, rotation and axis
permutation); polymorphs stay separated (Task 24.4.5).
