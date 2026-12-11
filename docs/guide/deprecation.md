# Deprecation policy

`xtalforge` follows the stability policy in `docs/api/stability.md`. During
1.x an old name is never removed; it keeps working and points at its
replacement. The 2.0 migration guide collects the removals.

## Mechanism per surface

- **Rust**: mark the old item with
  `#[deprecated(since = "1.4.0", note = "use `new_name`; see the 2.0 migration guide")]`.
  The attribute is a compile-time warning, never an error, and the old item is
  covered by the freeze test.
- **Python**: emit `DeprecationWarning` once per process and name, with the
  replacement and the migration-guide path. The
  `xtalforge.deprecation_warning(name, replacement)` helper does this for
  extension code; pure-Python wrappers use `warnings.warn(..., DeprecationWarning)`.
- **WASM**: call `deprecation_warning(name, replacement)` once per page; it
  writes a `console.warn` with the same message. The function is exported so
  a wrapper package can use it without duplicating the policy.
- **CLI**: write one `warning[deprecated_name]: ...` line to standard error
  when a deprecated flag is used. Standard output and the JSON payload are
  unchanged, so scripts keep working.

## Removal rule

An alias may be removed only in a MAJOR release, after at least one MINOR
release with the warning, and every removal is listed in
`docs/api/naming.md` and the migration guide. The 2.0 checklist is Task 17.1.

## Checking

`scripts/check-rules.sh` keeps the 500-line and warning-suppression rules;
`scripts/check-parity.sh` keeps the surfaces aligned; the stability test in
`crates/xtalforge/tests` freezes the public names. A deprecated item is still
part of the frozen set until its removal release.

## 1.15.0 inventory

`docs/api/deprecations.json` is the machine-readable inventory. The first
set, removed in 2.0.0, is:

| Surface | Old | Replacement |
|---|---|---|
| Rust | `UffParams::x1` | `UffParams::vdw_radius` (`x1 = 2 * vdw_radius`) |
| Rust | `UffParams::d1` | `UffParams::vdw_energy` |
| Rust | `UffParams::z1` | `UffParams::effective_charge` |
| Python | `interpolate_structures` | `interpolate` |
| WASM | `supercell_info` | `Structure.supercell` |
| CLI | `symmetry detect --angle-tol` | `--angle-tolerance` |

`scripts/check-deprecations.sh` (run by `scripts/gate.sh`) fails when an
inventory entry has no warning in its surface source, and the facade test
`crates/xtalforge/tests/deprecations.rs` freezes the set. Runtime assertions
live in `crates/xtalforge-cli/tests/symmetry.rs`,
`crates/xtalforge-python/tests/test_deprecations.py` and
`crates/xtalforge-wasm/tests/deprecations.rs`: each deprecated name warns on
its surface, the replacement does not, and Python/WASM warn only once per
process/page.
