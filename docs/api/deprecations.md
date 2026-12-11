# Deprecations

The machine-readable inventory is [`deprecations.json`](./deprecations.json),
generated and checked by `scripts/check-deprecations.sh`. The policy and the
per-surface mechanism are in [`docs/guide/deprecation.md`](../guide/deprecation.md).

The 1.15.0 set (removed in 2.0.0) is six entries: three `UffParams` field
aliases, Python `interpolate_structures`, WASM `supercell_info` and the CLI
`symmetry detect --angle-tol` alias. The JSON is the source of truth; do not
add a warning without an entry or an entry without a warning.
