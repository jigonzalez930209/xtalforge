# Disorder, derivative structures and cluster expansion

## Partial occupancies

`Site::occupancy` is in `[0, 1]`; `Site::disorder_group` identifies the
alternative occupants of one position. The P1 expansion carries both fields,
so every operation that expands, supercells or slices a structure keeps the
disorder information.

`xtalforge_analysis::disorder_groups(structure)` returns typed
`DisorderGroup { position, occupants, total_occupancy }` records.
`disorder_composition` aggregates the element occupancies and returns a
`DisorderComposition` with `formula()`, `cell_mass()` and `density(volume)`.
`disorder_formula` and `disorder_density` are the one-call helpers.
`disorder_scattering_weights` returns the per-element X-ray/neutron weights
used by the diffraction code.

## Derivative structures

`hnf_supercells(index)` enumerates the Hermite-normal-form supercells of a
given index in a deterministic order (index up to 128). `derivative_structures`
picks one supercell per parent-lattice point-group orbit, expands the parent
lattice points and disorder groups, and enumerates the symmetry-distinct
decorations with the stabilizer of each supercell. `DerivativeOptions` carries
the index range, `max_structures`, `max_candidates`, explicit `matrices`, and
`mode: DerivativeMode`:

- `Occupancy` (default) fixes the global composition of the disordered
  sublattice from the summed occupancies, using largest-remainder allocation;
- `Full` enumerates every decoration of the allowed species, including pure
  cells, with species labels distinct (the enumlib `full` convention);
- `Part` requires every species to appear and identifies species permutations
  (the enumlib `part` convention and the published Hart-Forcade tables).

Superperiodic decorations are excluded, matching enumlib's fixed-cell
enumeration. `DerivativeStructure { supercell, decoration, matrix,
symmetry_count }` records the ordered supercell, the HNF matrix and the number
of symmetry operations of the ordered cell. No random seed is taken, so the
same request gives the same list. The CLI accepts `--mode`, Python accepts
`mode=`, and WASM accepts the trailing `mode` argument.

## SQS

`special_quasirandom` keeps its binary API and adds multicomponent
correlation targets: pair, triplet and quadruplet shells plus an explicit
seed. `SqsResult` reports the structure, the achieved correlations and the
target list. The search is deterministic for a seed and reports the deviation
from each target rather than hiding it. Binary Ising pair/triplet correlations
match icet `ClusterSpace` cluster functions, and the objective is validated
against icet's exhaustive SQS in
`crates/xtalforge-analysis/tests/validation_sqs_icet.rs`.

## Cluster-expansion features

`ClusterLattice::new` builds the neighbour shells of a decorated lattice and
`cluster_correlation_vectors(&decorations, &options)` returns a
`ClusterCorrelationSet` with one `ClusterCorrelationVector` per decoration.
Each vector stores the shell label, cluster order and correlation value for
external fitting. No fitting engine is shipped; this is the feature export.

Parity keys: `disorder`, `derivative_structures`, `sqs`, `multicomponent_sqs`, `cluster_expansion`.
