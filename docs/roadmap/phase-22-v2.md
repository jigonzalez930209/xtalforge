# Phase 22 — 2.0 API redesign and freeze

**Goal:** remove what Phases 11-21 deprecated, make the few breaking changes
that cannot be done additively, and freeze the 2.0 API. This is the only
phase allowed to break the 1.x API (AGENTS.md section 5.1, MAJOR bump).

**Release gate:** `v2.0.0-rc.N`, a fixes-only stabilization period, then
**v2.0.0**.

**Start condition (2026-12-10):** Phase 22 starts only after
[Phase 23](./phase-23-road-to-2.md) (scientific debts and the `v1.15.0`
deprecation release that AGENTS.md 5.1 requires) and
[Phase 24](./phase-24-validation.md) (strict validation) are complete or
explicitly descoped with a `Note:`. Subtasks 22.1.4-22.1.6, 22.2.3, 22.3.3
and 22.4.4 were added from the 2026-12-10 review.

Note: this phase was numbered 17 until 2026-11-13, when Phases 17-21
(consolidation, simulation engines, magnetism/disorder/spectroscopy,
structure generation, ML-ready data) were inserted before the 2.0 break. No
subtask had been ticked, so the tasks were renumbered from 17.x to 22.x.

---

## Task 22.1 — Remove deprecated surface

- [ ] 22.1.1 Remove every item deprecated in 1.x (text-in/dict-out Python
  functions, `any`-returning WASM exports, option aliases from 11.4.1).
- [ ] 22.1.2 Unified option names and order across the four surfaces,
  enforced by a generated naming test from `docs/api/naming.md`.
- [ ] 22.1.3 One options struct per operation family with `#[non_exhaustive]`
  and builders, so future fields stop being breaking changes.
- [ ] 22.1.4 Angles in degrees at every boundary
  Description: remove the radians angle-tolerance alias deprecated in
  `v1.15.0` (Task 23.2.13); every surface takes degrees (AGENTS.md
  section 8).
- [ ] 22.1.5 NumPy and typed-array results
  Description: PXRD, forces, stress, grids and meshes return
  `numpy.ndarray` in Python (the 12.2.1 note) and typed arrays in WASM; the
  1.x list shapes deprecated in `v1.15.0` are removed.
- [ ] 22.1.6 Honest adsorption and pore names
  Description: `pore_limiting_diameter` and the other pore names mean the
  Zeo++-compatible values (Task 23.2.4); the voxel values keep their
  `_voxel` names; the heuristic loading estimator exists only as
  `mof_henry_screening` (Task 23.2.1).

## Task 22.2 — Errors and exit codes

- [ ] 22.2.1 One public error type in the facade (`xtalforge::Error`) with
  `code()`, `category()` and source chaining; crate errors convert into it.
- [ ] 22.2.2 CLI exit codes by category (2 usage, 3 input, 4 unsupported,
  5 numerical, 6 limit, 7 engine, 70 internal); Python exception subclasses
  per category; JS `Error.category`.
- [ ] 22.2.3 Error-code catalogue
  Description: `docs/api/errors.md` generated from the code: every code with
  its category, the surfaces that raise it, an example message and the fix;
  a test fails when a code is missing from the page.

## Task 22.3 — Data formats

- [ ] 22.3.1 `schema_version` 2 for the serialized structure (properties,
  provenance, disorder, magnetic moments as first-class fields) with a reader
  for version 1.
- [ ] 22.3.2 Project `format_version` bump with a 1.x importer.
- [ ] 22.3.3 Schema v2 validated in every language
  Description: the same fixtures validate against the v2 JSON Schema in
  Rust, Python (`jsonschema`) and JavaScript (`ajv`), and every v1 fixture
  converts to v2 without loss.

## Task 22.4 — Freeze and release

- [ ] 22.4.1 `docs/guide/migration-2.md`: every removed or renamed item with
  its replacement, in the four surfaces, plus an automatic `xtalforge migrate`
  for workflow and project files.
- [ ] 22.4.2 Freeze test extended to the 2.0 surface (Rust public items, CLI
  `--help` and `--json` shapes, `.pyi`, `.d.ts`).
- [ ] 22.4.3 Release `v2.0.0-rc.1`, collect feedback, fixes only, then
  `v2.0.0` with the release checklist (AGENTS.md section 5.4).
- [ ] 22.4.4 Validation gate
  Description: Phase 24.15.4 (`scripts/validate.sh --tier full` and the
  campaign summary) is green on the commit tagged `v2.0.0-rc.1` and on the
  final `v2.0.0` commit.
