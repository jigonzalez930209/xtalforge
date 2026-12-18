# Symmetry detection and the moyo backend

## Isolation

`moyo` is used only inside `xtalforge-symmetry::convert`, `dataset` and
`spacegroup`. The public API uses core `SymOp`, `Lattice` and `Structure`
values, so replacing the backend does not change callers or bindings. The
crate never exposes a moyo type.

## Conversion

The lattice rows are the vectors a, b and c. moyo's `Lattice::from_basis`
takes the same row convention and stores columns internally; the conversion
uses it directly and a round trip is tested.

Positions are fractional column vectors. Atom types are `(Z, occupancy)`
pairs rounded to three decimals and mapped to dense integers in
first-appearance order. This is stricter than spglib, which types by atomic
number only: a partially occupied site cannot become equivalent to a fully
occupied one.

## Detection

![Symmetry detection](/diagrams/symmetry-detection.svg)


`MoyoDataset::new(cell, symprec, angle_tolerance, setting, false)` performs the
iterative search, identifies the space group and standardizes the cell. The
moyo operations are converted to `SymOp`, keeping exact integer rotations and
fractional translations.

`Setting::Spglib` is the default because the golden data comes from spglib.
The detected Hall number can differ from the file header when two origin
choices are possible: Si is detected as Hall 525 (`F 4d 2 3 -1d`, origin
choice 1) at `symprec = 0.001`, which matches the Crystal-Builder header.

## Space-group operations

`HallSymbol::traverse()` returns one operation per rotation; the centering
translations are expanded explicitly (`base` plus `base * centering`) to give
the operations of the conventional cell. Fm-3m therefore has 192 operations,
not 48.

## Corpus exceptions

At the golden `symprec = 0.001`, the full corpus sweep matches the header
group for every file except:

| File | Header | Detected | Reason |
|---|---|---|---|
| `CFA1.cif` | 150 | 5 | coordinates are rounded to four decimals; 0.005 A recovers 150 |
| `cod/MIL-101.cif` | 227 | 1 | disordered/partial framework; large-cell search needs a looser tolerance |
| `cod/MIL-100.cif` | 227 | 1 | same as MIL-101 |
| `cod/PCN-222.cif` | 191 | 177 | disordered metal sites lower the type symmetry |
| `cod/MIL-88B.cif` | 190 | 40 | flexible framework with rounded coordinates |
| `edge/special_position.cif` | 2 | 221 | synthetic edge case; the header is not the symmetry of the coordinates |

The occupancy part of the atom type also explains some lower groups. The list
is intentionally explicit: a deviation is a documented tolerance or disorder
effect, not silently accepted.

## Setting a group

`Reinterpret` writes the current sites as the asymmetric unit of the requested
group and attaches its operations; the P1 expansion may therefore create or
merge atoms, which is the caller's responsibility.

`Impose` starts from the P1 cell. For every atom it applies every operation of
the target group, matches each image to the atom within 0.5 Angstrom (minimum
image), and averages the positions. The averaged positions are
deduplicated by element and a `1e-5 A` threshold. The report carries
`n_input`, `n_output` and the largest displacement; a large displacement is a
warning that the requested group is not a good description of the cell.

`asymmetrize` picks the first atom of each detected orbit and copies its
label, occupancy, displacement parameters, charge, disorder group and props;
`to_p1` produces a plain P1 structure with unique labels.

## Complexity

The search is moyo's iterative algorithm; it is not linear in the atom count
for large disordered cells. The small-corpus test runs in seconds; the full
sweep is `#[ignore]` and run manually before a release.

## Band paths

The 14 Bravais entries and their special points come from ASE 3.29
(`data/kpaths.json.gz`). A conventional cell alone cannot reveal centering, so
`band_path_for_structure` uses the detected space group's Bravais class. The
points are fractional reciprocal coordinates; multiplying by the user's
reciprocal basis (with `2 pi`) gives the Cartesian `k` axis, and the cumulative
distance is the path abscissa.

The rhombohedral points depend on the rhombohedral angle, so hR is computed
from the actual primitive or conventional hexagonal cell (RHL1 below 90
degrees, RHL2 above) instead of the fixed table entry. Path labels ending in a
digit (`B1`, `P1`, `S1`, ...) are parsed as one label. The ASE `oC` entry is
used for moyo's `oS` Bravais class. The aP, mC, mP and tI tables are still
fixed to their reference cells; their points are not general for other cell
parameters and differ from pymatgen's cell-dependent paths (Task 24.3.6).

## Molecular point groups

The detector takes a non-collinear pair of atom vectors as a frame, maps it
onto every pair with the same element pattern and both normal orientations,
and keeps the rotations that permute the molecule. The pair test uses the
perpendicular distance `|v_i x v_j| / max(|v_i|, |v_j|)`, so a small bent
molecule at a 0.3 A tolerance is not mistaken for a collinear one. Candidate
rotations that are closer than a radius-scaled threshold are deduplicated so
noisy fullerene coordinates do not inflate the group order. Proper rotations,
mirrors and the inversion are counted and mapped to a Schoenflies symbol; a
mirror is an improper operation of order two, not merely a trace near one. The
table covers the common crystallographic and molecular groups including `Ih`
(C60); groups outside the table are rejected.

A molecule whose atoms lie on one line within the tolerance is classified
without building a finite operation list: `D*h` (`D∞h`) when every atom has an
identical element at its inverted position, otherwise `C*v` (`C∞v`). Those
infinite groups report zero operation counts and the finite operation-list
APIs reject them. Validation covers 17 molecules: 12 NIST CCCBDB Release 22
experimental geometries with per-molecule citations, RDKit BDC/BTC/porphine,
analytic staggered ferrocene and ideal truncated-icosahedron C60, all matching
pymatgen `PointGroupAnalyzer` exactly.

## Layer groups

`layer_groups` exposes the 80 layer groups and their 116 Hall settings with
the general-position operations and Wyckoff labels from moyo. Pyxtal 1.1.5 is
the reference for the symbols, operation sets and Wyckoff multiplicities; three
groups (52, 62 and 64) differ by an origin/setting alias that is recorded in
`tests/reference/symmetry/layers.json`. `detect_layer_symmetry` is validated on
all 80 groups by building a two-element general-position layer from the pyxtal
operations, and on graphene (80), h-BN (78) and a 1H-MoS2 monolayer (72).

## Reduction

The structure-level reduction converts every P1 atom to Cartesian, then to the
reduced lattice, wraps it and drops boundary duplicates. The row transform is
the transpose of moyo's column transform; its determinant is `+1` for a
right-handed input. Volume and atom count are preserved by construction.

## Brillouin zone

The zone is the intersection of the half-spaces `G . x <= |G|^2 / 2` for the
reciprocal vectors within the search box. Task 24.3.6 validates the volume
`(2 pi)^3 / V` and the vertex/face/edge counts against SciPy's central
Voronoi cell for all 14 Bravais variants. A cube large enough for the most
distant reciprocal vector is clipped face by face; each cut contributes a cap
polygon ordered around the plane normal. The initial cube uses the longest
vector, not the shortest, so anisotropic cells (a 20 Angstrom vacuum axis, for
example) keep their hexagonal prism instead of collapsing to the c* box.
Vertices and edges are deduplicated by distance. The fcc primitive cell yields
the truncated octahedron (14 faces, 24 vertices, 36 edges). The structure
entry point detects the primitive cell first, so conventional centred cells
use the primitive Bravais lattice.

## Tolerance ladder and diagnostics

The ladder runs the search at `1e-5 ... 0.5 A` and groups consecutive samples
with the same Hall number. Diagnostics compare each atom with the nearest
image of every operation of the requested group; an atom already on the group
gives zero deviation.

## Subgroups

moyo enumerates the translationengleiche and klassengleiche classes from the
primitive operations. The current wrapper exposes the representatives, their
index, depth, operations and conjugate count. Naming each subgroup requires
moyo `identify` on the subgroup operations in a reduced basis; that and the
symmetry-lowering workflow are the remaining parts of Task 2.7.
