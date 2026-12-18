# MOF deconstruction, open metal sites and native porosity

**Tasks 10.1-10.3.** References: MOFid (Bucior et al., *Mol. Syst. Des. Eng.*
2019), MOFChecker/MOSAEC quality flags, CrystalNets.jl (topology), Zeo++
(PLD/LCD/ASA), CoRE MOF 2019/2024 and QMOF.

## Cleaning

The checker starts from the P1 expansion and the perceived bond graph. It
reports overlapping atoms (distance below 0.4 Angstrom), unbound atoms and
fragments (connected components other than the largest), impossible valences
from the sum of bond orders, hypervalent carbon, missing hydrogens on
under-coordinated carbon, partial occupancies, metals below four bonds and,
for metal-containing frameworks only, the charge balance of Task 9.3.3.
Every finding has a severity (`info`, `warning`, `error`), the involved atoms
and a suggested fix verb.

Solvent removal takes the largest component as the framework. Each other
component is matched against the embedded formula table (water, alcohols,
DMF, DMF analogues, DMSO, acetonitrile, acetone, THF, ethers, chlorinated
solvents, benzene, toluene, hexane, cyclohexane); a small organic fragment
without a metal is treated as solvent even when it is not in the table. Free
counter-ions are kept unless `remove_ions` is set. Bound fragments are never
removed because they belong to the framework component.

## Deconstruction

The "all-node" rule assigns every metal atom and every non-carbon atom
directly bonded to a metal (plus its hydrogens) to a node. Metals that share a
non-carbon bridge are joined into one node (union-find). The remaining atoms
of the main component form linkers. A linker with two connections becomes an
edge of the contracted net; a node or a higher-connected linker becomes a net
vertex. Edges carry the lattice image that makes the two node centroids
nearest neighbours. The quotient graph is identified against the embedded
RCSR index by its coordination sequence and point symbol; ties are reported
as a name set. The number of bond-graph components that contain a metal is
the interpenetration count.

MOFid is a deterministic subset of the published syntax:
`MOFid:{topology}:{nodes}|{linkers}|{n}`. Each unit is turned into a graph
with external bonds cut, atom colours are refined five times from
`(element, degree, neighbour colours)`, the atoms are sorted by colour and a
depth-first SMILES writer emits the string. MOFkey is the SHA-256 of MOFid.

The 2026-11-17 campaign built the upstream MOFid tool and ran it on the ABAVIJ
test CIF: it reports `rtl` topology with the pyridine-carboxylate linker
`[Co].[O-]C(=O)c1ccncc1`. The xtalforge subset reports `unknown` topology with `N`, `O` and `[Co]`
nodes and an aliphatic linker instead. That is a real parity gap in the
deconstruction, not just a naming difference; it is recorded here so the
subset is not presented as a faithful MOFid port.

## Open metal sites

`OpenMetalCriterion::Voronoi` (the default) takes the coordination shell from
the Voronoi tessellation with a 3.5 Angstrom cutoff. A metal is open when its
coordination number is below the typical value of its family (6 for
first-row transition metals, 6 for alkali metals, 7 for alkaline earths, 8
for lanthanides) and the vector sum of its neighbour directions leaves a
non-zero free direction. The clearance along that direction is read from the
distance grid; a probe of 1.2 Angstrom fits when the clearance reaches that
radius.

`OpenMetalCriterion::Core` is the criterion that generated the `Has_OMS` and
`Open_Metal_Sites` columns of the CoRE MOF 2019 tables (Task 24.8.3), ported
from MIT-licensed `open_metal_detector` 2018.12.3:

1. Every atom takes its Cordero et al. (2008) covalent radius from the bundled
   `crates/xtalforge-mof/data/open_metal_radii.json`. Only non-metals (`H, D,
   B, C, N, O, F, P, S, Cl, Se, Br, I`) are excluded from the metal list.
2. Two atoms are bonded below `r_i + r_j + tolerance`, with tolerance `0.2`
   Angstrom when either radius exceeds `1.95` Angstrom and `0.5` Angstrom
   otherwise. The first coordination sphere of a metal contains the atoms
   within that cutoff.
3. The sphere is pruned recursively: two bonded atoms cannot both remain in
   the sphere unless both are carbon or both are the same metal as the centre.
   On a conflict the atom farther from the centre is removed (equal distances
   remove the earlier atom).
4. A metal with at most three linkers is open. Otherwise the atoms are
   translated to the nearest periodic image around the centre and every triple
   defines a plane (normal from the cross product). A point counts as on the
   plane when the angle between it and its projection onto the plane, viewed
   from any of the three defining atoms, is below 15 degrees. The site is open
   when all other non-planar atoms lie on one side of a plane and either the
   metal is on the plane or lies on the opposite side.
5. The free direction opposes the sum of the centred linker vectors,
   `clearance` is zero and `accessible` is true because the CoRE criterion has
   no probe-clearance step; `cutoff` and `solid_angle` are ignored.

### CoRE MOF 2019 validation

The committed subset fixture `tests/reference/mof/open_metal_sites.json`
(from `scripts/reference/mof/open_metal_sites.py`) records the published
`Has_OMS` / `Open_Metal_Sites` columns (`ASR_20241119.csv`) and mofchecker
0.9.6's `no_oms` check on the 18 CoRE frameworks. The Rust Core
criterion reproduces all 18 substructures exactly. mofchecker differs from the
CoRE columns on three of those 18: FALZOI (mofchecker reports Al open,
CoRE `No`), OFERUN (Zn open, CoRE `No`) and HUCBAJ (mofchecker reports In and
Li, CoRE only Li). mofchecker checks a symmetry-reduced primitive cell with a
VESTA-cutoff graph and pymatgen `LocalStructOrderParams` (`OP_DEF` CN 4-8
weights and a 0.5 open threshold, CN <= 3 open, CN > 8 unresolved), whereas
the CoRE columns use the Cordero-radius plane criterion above; the difference
is a definition difference, not a missing threshold.

The full 19,081-file CoRE MOF 2019 public v2 campaign
(`tests/reference/campaign/core_mof_oms.json`, generated by
`scripts/reference/mof/open_metal_sites.py --campaign` with the Python binding)
compared every `ASR_20241119.csv` and `FSR_20241119.csv` row against its
archive CIF with zero read or parse errors. The presence confusion matrix is
TP 10,447, TN 8,630, FP 1, FN 3 (agreement 19,077/19,081 = 0.999790), and the
sorted element sets agree exactly on 19,075/19,081 frameworks (0.999686).
Every disagreement is listed in the fixture:

- `GOJFAN_charged_pacman.cif` (CR/ASR and CR/FSR): CoRE lists U open, while
  this port returns closed. The two symmetric O candidates at equal distance
  are pruned in the opposite order because of floating-point image rounding;
  the reference open_metal_detector implementation keeps U open.
- `NCR/ASR/both/c6cc00589f_c6cc00589f2_clean_pacman.cif`: CoRE lists Zn open;
  open_metal_detector 2018.12.3 and this port return closed.
- `CR/ASR/c6cc00589f_c6cc00589f3_clean_pacman.cif`: CoRE lists no OMS;
  open_metal_detector 2018.12.3 and this port return Zn open.
- `NCR/ASR/both/c6cc01597b_c6cc01597b2_clean_pacman.cif`: the CIF contains
  Zn8 while the table row records Cu; this port returns Zn.
- `NCR/ASR/Chen_Manz/c6cc00862c_c6cc00862c2_clean_pacman.cif`: the CIF
  contains Cu8 while the table row records Zn; this port returns Cu.

The two GOJFAN exceptions are floating-point tie-breaking differences from the
Python reference detector (which keeps U open); the four `c6cc...` rows include
two table/archive composition mismatches and two cases where the published
CoRE flag differs from the reference detector itself. The full-archive
agreement remains above the 99 % acceptance threshold.

## Native PLD, LCD and ASA

The distance grid stores `distance to the nearest atom surface`. Its voxel
LCD is `2 * max(field)` and its voxel PLD is the largest probe radius for
which a connected component of samples spans the cell in at least one axis.
Samples are added in decreasing field order; a union-find joins active
periodic neighbours and records which of the six faces the component touches.
The first threshold at which a component touches opposite faces is the voxel
PLD radius, so the voxel PLD is `2 * radius`. Channel dimensionality repeats
the union-find at a fixed probe radius and counts the axes with a percolating
component.

The Zeo++-compatible fields `di`, `df` and `dif` do not come from the grid.
`zeo_pore_geometry` builds the periodic radical (power) Voronoi diagram over
atom spheres using the `radical_voronoi` cells and their polyhedron edges.
Nearby Voronoi vertices within 0.02 A are merged into network nodes; each
node radius is the minimum generating-atom `distance - radius` over the
cells that produce it, and each edge radius is the minimum generating-atom
distance to the edge segment minus its radius. A maximum-bottleneck
potential union-find over the directed periodic edges finds `D_f` as the
largest bottleneck of a non-zero lattice cycle. `D_i` is twice the largest
node radius, and `D_if` is twice the largest node radius in a percolating
component at the `D_f` threshold. This matches Zeo++ 0.3 `network -res` on
the five committed prepared MOFs within 1.4e-5 A, including the radical
vertex/edge clearance convention. The grid's voxel percolation value stays
`pld`/`pld_voxel` in 1.x; from 2.0 `pld` becomes `df`.

Accessible volume is the number of samples with field at least the probe
radius times the sample volume. Void fraction is that volume over the cell
volume. Accessible surface area counts the grid faces whose two sides straddle
the probe threshold and multiplies by the face area; the area is reported per
mass (`A / (m * 1.66054) * 1e4`) and per volume (`A / V * 1e4`). These remain
voxelized estimates that converge from below as the spacing shrinks, exactly
like the generic distance grid of Task 5.2.

### Monte-Carlo ASA, AV, POAV and channels

`monte_carlo_porosity(structure, radii, &MonteCarloPorosityOptions)` follows
Zeo++ 0.3 `-sa`, `-vol` and `-volpo` with the equal channel/probe radius form
(`-sa r r`, `-vol r r`, `-volpo r r`) and reports the `-chan` dimensionality
of the probe-inflated accessibility network. The default options are probe
radius 1.2 A, 1000 surface directions per atom, 100000 uniform volume samples
and seed 1. Surface sampling uses a Fibonacci sphere rotated by a seeded random
quaternion per atom; each probe-expanded atom sphere is tested against its
expanded-sphere neighbours. Volume samples are classified by the exact
periodic distance to each atom surface: points outside the expanded spheres
are accessible, points inside the original atom spheres are ignored, and shell
points between the two spheres are probe-occupiable when a periodic
bounding-volume tree finds an accessible sample within that sample's clearance
radius. Periodic distances complete the square in the Gram quadratic form and
enumerate the admitted integer images, so skew cells are exact. Every random
choice comes from a local SplitMix64 stream, with no thread or platform
dependence.

Channel classification builds a second radical Voronoi network with atom
radii increased by the probe radius. Nodes and edges whose clearance is at
most zero are pruned; each connected component whose directed periodic edges
carry linearly independent integer lattice cycles has dimension 1 to 3 and is
a percolating channel, while a component with no non-zero cycle is an
isolated pocket. Surface and volume samples are mapped to their power-cell
owner atom and nearest-image sample ray; a sample is channel-accessible only
when a surviving node of that cell lies outside the sampling sphere, forms a
viable ray to the sample, and belongs to a percolating component. Isolated
cavities are therefore excluded from Monte-Carlo ASA, AV and POAV. Weighted
sites with an empty power cell stay in the tessellation as zero-volume
placeholders so atom indices remain aligned.

`PorosityReport` carries `mc_accessible_surface_area`, `mc_asa_per_mass`,
`mc_accessible_volume`, `mc_probe_occupiable_volume`, `mc_pov_per_mass` and
`zeo_channel_dimension` beside the grid fields; `PoreDescriptors` carries
`mc_asa_m2_g`, `mc_asa_m2_cm3`, `mc_accessible_volume`, `mc_void_fraction`,
`mc_probe_occupiable_volume`, `mc_pov_per_mass` and `zeo_channel_dimension`,
and the CLI, Python and WASM outputs expose the same JSON field names.
`zeo_channel_dimension(structure, radii, probe_radius)` returns the same
Zeo++ `-chan` dimensionality (0 to 3) from the probe-thresholded radical
Voronoi graph. Against Zeo++ 0.3 on HKUST-1, MOF-5, ZIF-8, MOF-74, UiO-66 and
the pocket-shell fixture with the Zeo radius table (reference run with
`-sa 1.2 1.2 10000`, `-vol`/`-volpo` with 100000 samples and `-chan 1.2`),
the worst relative differences are 0.51 % for ASA, 1.21 % for AV and 0.59 %
for POAV against the 2 % tolerance, and every channel dimensionality matches
(3 for HKUST-1, MOF-5, ZIF-8, UiO-66 and pocket-shell; 1 for MOF-74). The
pocket-shell structure surrounds an isolated cavity: its Monte-Carlo AV and
POAV exclude that pocket and match Zeo++ within 0.30 %. Both the MC
classification and `zeo_channel_dimension` are asserted in `zeo_pores.rs`
against `tests/reference/mof/zeo_pores.json`. The 100-framework CoRE campaign
remains open in Task 24.9.1.
