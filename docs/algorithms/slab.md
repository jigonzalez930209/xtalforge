# Slab construction

![Slab construction](/diagrams/slab.svg)

`surface_basis(hkl)` performs Euclid's algorithm on the three Miller indices as
column operations on the identity. The result is an integer, right-handed,
unimodular basis whose first two rows lie in `(hkl)` and whose third row
satisfies `h . v3 = 1`.

The slab lattice is `[a, b, normal * sign(rise) * height]`, where `height =
layers * |rise| + vacuum`. Atoms are placed in surface coordinates: one layer
is one unit along the third basis vector, the in-plane component of `c` is
removed by solving it in the `a,b` plane, and the vacuum becomes the final
fractional range. `SLAB_FLOOR` keeps the slab off the cell face so atoms on
the face are not drawn twice.

The cut is P1. Bond carrying through the cut needs the bond graph of Task 1.11
and is not in this pass; `Slab.cut` is zero until then.

## Validation convention

`crates/xtalforge-io/tests/validation_slabs.rs` compares all 35 faces
({100, 110, 111, 210, 211} on Cu, Fe, Mg, rutile, SrTiO3, quartz and MoS2)
with ASE 3.29.0 `surface` and pymatgen 2026.10.24 `SlabGenerator`. The
in-plane area, atom count, atomic-plane counts and pairwise in-plane/normal
position invariants match ASE at 1e-6; the normal matches the parent plane
normal.

Two reference conventions are documented deviations rather than assertions:

- pymatgen's `min_vacuum_size` is a minimum and ASE's `vacuum` is added on
  each side. `Slab.vacuum` is the requested parameter, so the final empty gap
  is not compared across tools.
- pymatgen's broken-bond count needs a caller-supplied bond dictionary.
  `Slab.cut` uses the structure's `BondRules` and is checked deterministic,
  not against a different bond model.

The (211) pymatgen slab uses twice the in-plane area of the ASE conventional
cell; the test records that factor rather than treating it as a mismatch.
