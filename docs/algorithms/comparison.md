# Structure comparison algorithms

**Tasks 9.1.1-9.1.3.** References: pymatgen `StructureMatcher` and
`analysis.structure_matcher`; Niggli (1928); Kabsch (1976) and Horn (1987).

## Matcher

1. Both structures are standardized with `symprec = stol`, reduced to their
   standardized primitive cells and Niggli reduced (`moyo` through
   `reduce_lattice`). Tying the symmetry tolerance to `stol` matches
   pymatgen's reduction: a small rattle is symmetrized before the comparison,
   so the settings, supercell and rattle variants reach the same primitive
   cell. The fractional coordinates are moved by the Cartesian mapping, so
   the reduction never changes geometry.
2. An integer matrix `M` is searched with `M * L2 ~ L1`: every row of `L1` is
   expressed in the basis of `L2`, rounded to the nearest integer vector, and
   accepted when the fractional error is at most `ltol`. All combinations with
   the required determinant are kept (up to 32, ordered by a length and angle
   score).
3. For each candidate, the second cell is mapped into the first and a
   translation is searched by anchoring up to the first eight atoms of the
   first structure on every species-compatible atom of the second. The atoms
   are assigned greedily to the nearest unmatched partner within `stol`, the
   translation is refined twice by the mean minimum-image displacement of the
   assignment, and the final assignment must cover every atom.
4. The best RMS displacement over all candidates is returned. Supercell
   matching uses a determinant equal to the atom-count ratio (and the volume
   ratio must agree), and the smaller structure is expanded before matching.

Tolerances default to `ltol = 0.2`, `stol = 0.3` Angstrom and
`angle_tol = 5` degrees. Species are compared exactly, by canonical element,
or ignored.

## Validation

Task 24.4.1 compares this implementation with pymatgen 2026.10.24
`StructureMatcher` (`ltol = 0.2`, `stol = 0.3`, `angle_tol = 5`, primitive
cells, supercells enabled) on 96 pairs: 35 catalogue materials and their
setting, supercell, permutation and rattle variants, the TiO2 and SiO2
polymorphs, an ordered/disordered alloy decoration and a near-duplicate atom
shift. The positive/negative confusion matrix and the equality classes are
identical to pymatgen.

The fixture records pymatgen's `get_rms_dist`, which normalizes by the volume
per site while this API reports the RMS displacement in Angstrom. The two
agree within 1e-4 A on every matched pair; the largest difference is the
gypsum `rattled_1e-2` pair (8.5e-5 A), recorded as a deliberate tolerance
rather than tightened because the symmetry tolerances of the two
preprocessing paths differ slightly. Exact pairs agree at 1e-6 A.

Kabsch alignment is checked against scipy 1.18.1
`Rotation.align_vectors` (rotation, translation, RMSD and aligned
coordinates, 1e-10) and against RDKit 2026.9.3. RDKit stops its iterative
alignment at an internal threshold, so its fixture cases were selected where
it reaches the exact optimum; the aligned coordinates then agree at 1e-10.
Periodic RMSD is checked against pymatgen's minimum-image distances at 1e-6 A.

## RMSD and alignment

The periodic RMSD uses the minimum image of the first cell for the fractional
difference of each mapped pair. Kabsch alignment uses Horn's quaternion
method: the 4x4 matrix built from the cross-covariance is diagonalized with
Jacobi rotations and its largest eigenvector gives the rotation. The result is
deterministic and needs no external linear-algebra routine.

## Equality classes

Structures are visited in input order and joined to the first class whose
representative matches; this gives a deterministic partition independent of
hash iteration order.
