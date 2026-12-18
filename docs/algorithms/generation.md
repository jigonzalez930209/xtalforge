# Generation and global search algorithms

This page records what the Phase 20 generators do, which approximations they
make and how the acceptance checks work.

## Wyckoff-constrained crystals

Given a composition and an ITA number, the generator:

1. Lists the Wyckoff positions of the group (`moyo` tables through
   `xtalforge_symmetry::WyckoffPosition`).
2. Finds combinations of at most four distinct positions whose multiplicities
   add up to each element count. The composition may be scaled by a common
   factor up to six to match the conventional cell (for example one formula
   unit of NaCl in a face-centred cell).
3. Evaluates each coordinate template at random free parameters. The template
   grammar is a sum of rational constants and at most one variable per
   component: `x`, `1/2-x`, `-y+1/4`, `2x`, `x-y`.
4. Builds one representative site per orbit and keeps the Hall symbol and the
   explicit operations, so the normal P1 expansion produces the cell.
5. Rejects a candidate when an orbit collapses to fewer images than its
   multiplicity, the periodic minimum distance is below `min_distance`, or a
   symmetry search returns a different ITA number.

A generic free parameter gives the requested group; accidental extra symmetry
is rejected rather than repaired. The lattice follows the crystal system and a
target volume `volume_per_atom * N`; axial ratios are drawn from `[0.85, 1.18]`
and the monoclinic angle from `[96°, 124°]`. Cubic cells have no free ratio, so
two seeds differ only through the free parameters of the Wyckoff orbits (a
structure with only fixed positions is the same for every seed).

### Seed statistics

`generation_statistics` runs the generator over a seed range and counts the
accepted crystals and the mean attempts per success. The repository test
`wyckoff_generation.rs` covers rock salt, hexagonal Mg, a range of groups and
the determinism of one seed; the algorithm page does not claim a 10 000-seed
run in CI. The recommended check is:

```bash
cargo test -p xtalforge-generation --test wyckoff_generation
```

## Molecular crystals

The molecule is kept rigid. Each independent copy is placed at a Wyckoff
centre and rotated by a uniform random quaternion. The generator expands all
operations, groups images by centre, and requires:

- every operation that maps a centre onto itself maps the atom set onto itself
  within `tolerance` (greedy element-aware matching);
- no two images from different centres are closer than `min_distance`.

If either check fails the attempt is redrawn. The output keeps the requested
operations, so the P1 expansion reproduces the images.

## Layer and rod groups

Layers use moyo's 80 layer groups. The cell is `a`, `b` in the layer plane and
`c = 20 Å`; `a`/`b` follow the two-dimensional Bravais class (`mp`, `op`, `oc`,
`tp`, `hp`) and the target area per atom. The stacking direction is aperiodic,
so the slab is placed at `z = 1/2` and a free `z` parameter is drawn inside
`±LAYER_Z_SPAN` (`LAYER_Z_SPAN = 0.15`, a 6 Å slab for `c = 20 Å`); wrapping
never crosses the cell face and operations that flip `z` map the slab onto
itself rather than onto a periodic image. Acceptance requires the minimum
distance, the operation set preserving the atoms, and
`detect_layer_symmetry` returning the requested layer-group number.

moyo has no rod tables. The complete 75-rod-group table lives in
`data/rod_groups.json` (derived from PyXtal 1.1.5, MIT), with the full
operation set and the affine map from the free parameters to a representative
of every Wyckoff position. A rod is generated in a 20 Å × 20 Å × repeat cell
(`gamma = 120°` for the hexagonal groups, 90° otherwise); Wyckoff orbits are
selected with the same multiplicity solver as the crystal and layer
generators, and the operation set is verified directly on the expanded atoms.
This is a symmetry check, not a 3D space-group approximation.

## AIRSS-style random search

For each candidate `i` the search calls `generate_crystal` with
`seed = base + i`, relaxes with the selected calculator (UFF4MOF by default;
FIRE or L-BFGS), optionally relaxes the cell, builds a `Dataset`, deduplicates
with the Phase 16 matcher and sorts by energy per atom. Ties break by
candidate index, so the ranking is deterministic.

## Evolutionary search

1. The initial population comes from the random search or from a checkpoint.
2. The best `ceil(population * survival)` survive.
3. Each child is cut-and-splice crossover in the first parent's P1 cell:
   both parents are translated so their centroids coincide at the cell
   centre, then a random plane splits them and the child takes one side from
   each (the second parent is mapped into the first cell). Complementing the
   sides preserves the atom count without duplicating atoms; the recentring
   leaves periodic crystals unchanged and keeps cluster and molecule halves
   together.
4. With probability `mutation_rate`, each coordinate is displaced by
   `±mutation_sigma` and each lattice vector is strained by
   `±strain_sigma`.
5. The child is relaxed and rejected if it matches a parent or an already
   accepted sibling, and the population is truncated back to `population`.
6. The loop stops after `convergence_generations` without a `1e-4 eV/atom`
   improvement.

Because the child is a P1 assembly, the search does not impose a space group
on it. A caller that needs a symmetric child should symmetrize after the
search.

## Prototype identification

The catalogue uses the AFLOW Strukturbericht labels (A1, A2, A3, A4, A15, B1,
B2, B3, B4, B8_1, C1, C2, C14, C16, D0_3, E2_1, L1_0, L1_2, L2_1); the former
short labels B8, D03, E1, L10, L12 and L21 remain accepted as aliases of the
canonical entries. The signature is the ITA number, the sorted `(multiplicity,
Wyckoff letter)` pairs and the sorted stoichiometry counts. Candidates with
the same signature are built from the library, their species are remapped to
the input in first-appearance order, and the structure matcher reports the
RMS. The smallest RMS wins. Element identity is deliberately ignored, so KBr
identifies as the B1 rock-salt prototype.

`substitution_candidates` estimates oxidation states with the bond-valence
machinery and proposes ions from the embedded Shannon table with the same
charge and symmetric relative radius difference
`|r_to - r_from| / max(r_from, r_to)` within `radius_tolerance`. Candidates
are sorted by mismatch, then source element, target element and target charge.

## MOF enumeration

Combinations are shuffled with the seed and built in order until `limit`. Each
framework records topology, node, linker, structure, optional UFF energy,
framework descriptors, pore descriptors and an error string. Duplicates are
marked by MOFkey. The orientation fit behind the builder is the global Kabsch
fit from Phase 6: every assignment of connection points to incident slot
directions is tried (up to six, 720 permutations) and the smallest residual
wins.

## Determinism and limits

All draws come from a local SplitMix64 stream. Fixed reduction orders and
tie-breaks make the output independent of thread count. The parser is
bounded: 400 atoms per conventional cell, four Wyckoff orbits per element,
six composition scale factors, 64 attempts by default. The full PORMAKE
bundle is a feature (`mof-data`) because of package size.

## Validation

| Check | Test |
|---|---|
| Every generated crystal re-detects its group | `tests/wyckoff_generation.rs` |
| One seed is reproducible | `tests/wyckoff_generation.rs` |
| Molecular placement and P-1 detection | `tests/molecular_crystal.rs` |
| Layer and rod acceptance | `tests/lowdim_generation.rs` |
| Every prototype builds and re-detects | `tests/prototypes.rs` |
| Substitution rules | `tests/substitution.rs` |
| Prototype labels and substitutions against pymatgen | `tests/validation_prototypes.rs` |
| Ranking, deduplication and generations | `tests/search.rs` |
| Checkpoint resume and workflow document | `tests/search_workflow.rs` |
| LJ13/LJ38 minima, Si/NaCl prototypes, determinism and checkpoint equality | `tests/validation_global_search.rs` |
| MOF dataset, orientation and sweeps | `tests/mof_generation.rs` |
| Layer catalogue | `crates/xtalforge-symmetry/tests/layer_groups.rs` |
| All 230 space, 80 layer and 75 rod groups, multiplicities, minimum distances and PyXtal acceptance statistics | `tests/validation_random_crystals.rs` (fixture from `scripts/reference/materials/random_crystals.py`) |

`tests/reference/materials/prototypes.json` records pymatgen 2026.10.24
`AflowPrototypeMatcher` labels for all 19 catalogue prototypes and
`SubstitutionPredictor` single-substitution candidate sets for B1, B2, C1 and
E2_1 at tolerances 0.15 and 0.4 on a lambda table built from the same Shannon
radii (`lambda = -mismatch`, `alpha = -1000`). The validation test checks every
label exact where pymatgen has the prototype, that `identify_prototype` returns
it, and that the candidate sets and mismatches agree.
