# AGENTS.md — Project Memory and Rules

This file is the persistent memory of the repository. Every human and every AI
agent working here MUST read it first and keep it up to date. `CLAUDE.md` only
points here.

## 1. What this project is

`xtalforge` is a pure Rust library for building, manipulating, analysing and
exporting crystal structures. It ports everything the headless core of the
Python application **Crystal-Builder** does (`/home/lestad/github/Crystal-Builder`,
package `xtal/`, about 95 000 lines; the PySide6/VTK GUI in `xtalapp/` is out
of scope). It reuses proven code from **sci-form**
(`/home/lestad/github/sci-form`, by the same maintainer as this project) and
uses the **moyo** crate for symmetry.

It is delivered through four surfaces developed together, always at parity:

1. Rust API (the source of truth; facade crate `xtalforge`)
2. CLI (binary `xtalforge`)
3. Python bindings (pyo3 + maturin; PyPI package `xtalforge`)
4. WebAssembly bindings (wasm-bindgen; npm package `xtalforge-wasm`)

The names `xtalforge` (crates.io, PyPI, npm) and `xtalforge-wasm` (npm) were
free on 2026-11-08. Reserve them early (Task 0.6.5).

## 2. Hard rules (non-negotiable)

1. **No code file may exceed 500 lines.** This applies to every source file
   (`.rs`, `.py`, `.pyi`, `.ts`, `.js`, `.vue`, `.sh`, `.toml`, `.yml`),
   including tests, benches, examples, build scripts and generated code.
   Large tables are stored as data files (`.json`, `.json.gz`, `.bin`,
   `.cif`, `.cgd`, `.csv`) under `data/` and embedded with
   `include_bytes!`/`include_str!` or loaded lazily; they are never written as
   giant Rust literals. Data embedded into a published crate lives in that
   crate's `data/` directory (so `cargo package` includes it); the workspace
   `data/` holds canonical files, external bundles and repository-only assets.
   Markdown (`*.md`) has NO size limit. When a file
   approaches 400 lines, split it by responsibility before adding more.
   Enforced by `scripts/check-rules.sh` locally and in CI.
2. **Language is unrestricted.** The former English-only rule is retired
   (2026-11-08). No language check runs in CI; Spanish is allowed in code,
   docs, commit messages and data keys. Keep identifiers and stable error
   codes self-describing so the API remains usable across languages.
3. **Pure Rust by default.** Default features depend only on pure Rust crates.
   Anything needing a native library (ONNX Runtime, BLAS) or an external
   program (DFTB+, xtb, Zeo++, ORCA, Blender) is optional, behind a feature
   flag or a runtime engine probe, and documented.
4. **Surface parity.** A public capability is not done until it exists in the
   Rust API, the CLI, Python and WASM, is listed in `docs/api/parity.md`, and is
   documented in the VitePress site. A capability that cannot exist on a
   surface (filesystem, subprocesses or threads in WASM) is recorded as an
   explicit, justified exception in the parity matrix.
5. **No panics on user input.** Fallible functions return `Result<_, Error>`.
   `unwrap`, `expect`, `panic!` and unchecked indexing on external data are
   forbidden outside tests (clippy lints enforce `unwrap_used`, `expect_used`).
6. **Deterministic results.** Same input and options give the same output,
   independent of thread count and platform. Random algorithms take an
   explicit seed. Parallel reductions use a fixed order.
7. **Docs travel with code.** Every change updates, in the same commit, the
   relevant roadmap checkboxes, API pages, algorithm pages when behaviour
   changes, the parity matrix, and the `Unreleased` section of `CHANGELOG.md`.
8. **Attribution.** Code ported from sci-form or Crystal-Builder, and every
   third-party data set, is recorded in `THIRD_PARTY.md` with its license
   before it is merged. Each ported file starts with a comment naming its
   origin (`// Ported from Crystal-Builder xtal/core/slab.py (MIT).`).
9. **Golden-data validation.** Every ported algorithm has tests against golden
   data produced by the reference implementation (Task 0.9) with documented
   tolerances. A deliberate deviation is recorded in the algorithm page.
10. **Zero warnings.** Compiler, clippy and rustdoc warnings are errors.
    `[workspace.lints.rust]` denies warnings and missing docs. Never silence a
    warning with `#[allow(dead_code)]`, `#[allow(unused_*)]`,
    `#[allow(warnings)]`, `#[expect(...)]` or an equivalent tag; fix the cause.
    `scripts/check-rules.sh` rejects these attributes. The test-only clippy
    allowances, a binding-signature `too_many_arguments` allowance, and the
    documented `unsafe_code` relaxation in the pyo3 binding crate are the only
    exceptions.
11. **Resource guard and build hygiene.** Every local build, test, bench and
    run goes through `scripts/resource-guard.sh`: an 8 GiB memory ceiling, no
    swap and all CPUs, with incremental compilation disabled and the safety
    check first. Disk use is not throttled or checked.
    `scripts/check-safety.sh` rejects `unsafe` outside
    the documented pyo3 allow and explicit leak APIs. The Cargo runner
    re-enters the guard for test and run binaries, and the pre-commit hook runs
    clippy through it; hosted release runners (macOS, Windows and CI) are the
    documented exception. See `docs/guide/resource-guard.md`.

### 2.1 Commit discipline (mandatory for every code agent)

- **Unit.** A commit contains only files that live in the same directory. A
  leaf directory (one with no child directories) is the minimum entity: all
  related files of that directory travel together. The repository root and
  intermediate directories are entities for the files they contain themselves;
  never mix those files with files from a child directory.
- **Subject.** `feat(<scope>): <summary>` for new behaviour or capabilities and
  `ref(<scope>): <summary>` for refactors, cleanups and maintenance. `<scope>`
  is the crate (`core`, `symmetry`, `io`, `cli`, `python`, `wasm`), `docs`, or
  the path being touched (`docs/guide`, `scripts`, `workspace`).
- **Body.** List the completed tasks from hardest to easiest, one `- ` bullet
  per task, with the roadmap number and a short result. A commit with no
  roadmap task lists its work items in the same order.
- **Splitting.** If a change spans directories, split it into one commit per
  directory instead of widening the commit.
- These rules apply to every agent and every change, including documentation,
  CI and small fixes. Amend or split the commit rather than bypassing them.
- `scripts/install-hooks.sh` installs optional hooks that enforce the
  one-directory rule (pre-commit), the subject format and the task list
  (commit-msg). Agents must not use `git commit --no-verify` unless the
  maintainer explicitly asks.

### 2.2 Test layout (mandatory for every code agent)

- Every Rust library crate keeps its tests in `crates/<crate>/tests/`, one
  file per functionality or module. Tests use the public API only.
- Do not put `#[cfg(test)]` unit-test modules in `src/`; the test list of a
  library is independent of its source files.
- Fixtures live in `crates/<crate>/tests/fixtures/` and are loaded with
  `include_bytes!` or `include_str!` from the test file.
- Every public operation has at least one test, including its error paths.
- Test-only clippy allowances may be declared at the top of each test file;
  they are the only `allow` attributes accepted in the repository.
- Integration tests for the CLI, Python and WASM live in the same
  `crates/<crate>/tests/` directory, next to the Rust tests of that surface.

## 3. Roadmap workflow

The roadmap lives in `docs/roadmap/`, one file per phase plus `index.md`:
`phase-00-foundations.md` … `phase-22-v2.md`.

Structure: **Phase → Task (`N.M`) → Subtask (`N.M.K`, with a checkbox)**.

```
## Task 1.2 — Lattice
- [ ] 1.2.1 Subtask title
  Description: what to build, the reference source, inputs and outputs,
  acceptance criteria, surfaces affected.
```

Rules for agents:

- Work on one subtask at a time; read its whole description and the reference
  source files it names before writing code.
- Mark a subtask `[x]` only when code, tests, all four surfaces (when the
  subtask is user-visible) and docs are done and merged.
- Never delete subtasks. If scope changes, strike the title with `~~text~~`
  and add a `Note:` line explaining why and where the work moved.
- New work discovered during a subtask becomes a new subtask with the next
  free number in the right task; numbers are never reused.
- Roadmap files may be as long as needed.

## 4. Repository layout (target)

```
xtalforge/
├─ AGENTS.md  CLAUDE.md  README.md  CHANGELOG.md  THIRD_PARTY.md
├─ LICENSE-MIT  LICENSE-APACHE
├─ Cargo.toml                 workspace; single source of truth for the version
├─ crates/
│  ├─ xtalforge-core/         elements, lattice, sites, structure, P1, supercell, slab,
│  │                          neighbors, bonding, rings, groups, measure, limits
│  ├─ xtalforge-symmetry/     moyo integration, space groups, Wyckoff, reduction,
│  │                          subgroups, point groups, Brillouin zone, k-path
│  ├─ xtalforge-io/           format registry and all readers/writers, project files
│  ├─ xtalforge-commands/     undoable commands, document, selection, tracking, workspace
│  ├─ xtalforge-view/         view settings, draw styles, colormaps, scene data, STL
│  ├─ xtalforge-ff/           Calculator trait, UFF/UFF4MOF, QEq/EQeq, Ewald,
│  │                          optimizers, scans, vibrations, phonons, thermo, engines
│  ├─ xtalforge-engines/      Input sets, output parsers, electronic structure, jobs
│  ├─ xtalforge-analysis/     PXRD, grids, porosity, voids, topology, RCSR, interpenetration
│  ├─ xtalforge-build/        molecules, substituents, fill, carbon, graphene, nanotubes,
│  │                          fullerenes, polymers
│  ├─ xtalforge-mof/          MOF builder (PORMAKE port) and its data
│  ├─ (xtalforge-powder)      planned; the powder code lives in xtalforge-analysis
│  ├─ xtalforge-modules/      module registry, jobs, run records, reports
│  ├─ xtalforge-agent/        session verbs, inspection, diagnostics, MCP server
│  ├─ xtalforge/              facade crate re-exporting everything (published)
│  ├─ xtalforge-cli/          binary `xtalforge`
│  ├─ xtalforge-python/       pyo3 bindings
│  └─ xtalforge-wasm/         wasm-bindgen bindings
├─ data/                      data files embedded or loaded by the crates
├─ tests/                     corpus, golden data, shared test vectors
├─ scripts/                   check-rules.sh, sync-version.sh, golden-data tools
└─ docs/                      VitePress site (guide, api, algorithms, demos, roadmap, changelog)
```

Crates are created when their phase starts; an empty crate is not published.

## 5. Versioning rules

All crates and all four surfaces share **one version** (lockstep). The single
source of truth is `[workspace.package] version` in the root `Cargo.toml`.
Tags are `vX.Y.Z`. Releases happen when a group of tasks is complete, never on
a timer.

### 5.1 Stages and when each number changes

| Stage | Versions | Enters when | Bump rules |
|---|---|---|---|
| Bootstrap | `0.0.0` (never published) | now | no releases |
| Early | `0.0.1`, `0.0.2`, … | Phase 1 complete **and** Task 2.1 merged → tag `v0.0.1` | Every release bumps PATCH, whatever it contains. Breaking changes are allowed but listed under `### Breaking` in the changelog. |
| Pre-stable | `0.1.0` … `0.y.z` | Phase 4 complete (force fields and optimizers usable) → tag `v0.1.0` | MINOR (`0.y`) for any breaking change on any surface, and when a phase completes. PATCH (`0.y.z`) for backward-compatible features, fixes, docs, data updates. |
| Stable | `1.0.0` and later | Phase 8 complete (API freeze, Task 8.8) | Strict SemVer: MAJOR for breaking changes on any surface, MINOR for new backward-compatible capabilities, PATCH for fixes only. |
| Stable 2 | `2.0.0` and later | Phase 22 complete (Task 22.4) | Same SemVer rules; 1.x items removed in 2.0 must have been deprecated in a 1.x release first. |

Release candidates (`X.Y.Z-rc.N`) are used only before `1.0.0` and before any
later MAJOR release.

### 5.2 What counts as public API (a change here can be "breaking")

- Public items of the facade crate `xtalforge` (names, signatures, types).
- CLI subcommand names, flags, exit codes and `--json` output shape.
- Python module, class and function names, keyword arguments, exception types.
- JS/TS exported names and TypeScript types of `xtalforge-wasm`.
- Error codes (`Error::code()` strings).
- The serialized structure schema (`schema_version`) and the project file
  format (`format_version`).

Independent version numbers that do NOT follow the crate version:
`schema_version` (integer, bumped on any change to serialized types),
`format_version` of project files (integer), and data bundles
(`data-YYYY.MM.DD`, for example the MOF and RCSR bundles).

### 5.3 Locations that carry the version

| Location | How it is kept in sync |
|---|---|
| `Cargo.toml` `[workspace.package].version` | edited by hand (source of truth) |
| Every `crates/*/Cargo.toml` | `version.workspace = true`; internal deps pinned `version = "=X.Y.Z"` by the script |
| `crates/xtalforge-python/pyproject.toml` | `dynamic = ["version"]`; maturin reads Cargo |
| `crates/xtalforge-wasm` generated `package.json` | generated by `wasm-pack`; the script verifies it |
| `docs/package.json` | rewritten by the script |
| `CHANGELOG.md` and `docs/changelog.md` | new section per release (`docs/changelog.md` includes the root file) |
| `README.md` install snippets | rewritten by the script |
| This file, section 6 | edited by hand at every release |

`scripts/sync-version.sh` (Task 0.6.1) writes the derived locations;
`scripts/sync-version.sh --check` fails CI on any drift.

### 5.4 Release checklist (copy into the release PR)

**There is no GitHub CI.** The maintainer runs the full local CI on the exact
commit that will be tagged; the tag-driven `release.yml` only builds and
publishes, and runs no tests. Never create a tag before this gate passes.

1. All roadmap checkboxes for the shipped scope are ticked.
2. Run the **local CI gate** from the repository root on the commit to tag.
   Every command runs through `scripts/resource-guard.sh` (8 GiB RAM, no swap,
   all CPUs, no incremental compilation); `scripts/gate.sh` wraps each step.
   Prefix a manual command with `scripts/resource-guard.sh --`:

   ```bash
   guard=scripts/resource-guard.sh
   $guard -- scripts/check-rules.sh
   $guard -- scripts/sync-version.sh --check
   $guard -- scripts/check-agent-version.sh
   $guard -- scripts/check-parity.sh
   $guard -- scripts/check-api-docs.sh
   $guard -- cargo fmt --check
   $guard -- cargo clippy --workspace --all-targets --all-features -- -D warnings
   RUSTDOCFLAGS="-D warnings" $guard -- cargo doc --workspace --no-deps
   $guard -- cargo deny check
   $guard -- cargo check -p xtalforge-wasm --target wasm32-unknown-unknown
   $guard -- scripts/build-wasm-packages.sh
   $guard -- scripts/check-wasm-size.sh
   $guard -- bash -c 'cd crates/xtalforge-wasm && wasm-pack test --node --release'
   $guard -- scripts/check-cli-start.sh
   $guard -- scripts/check-bench.sh
   $guard -- scripts/check-surfaces.sh
   $guard -- bash -c 'cd crates/xtalforge-python && maturin build --release'
   $guard -- python -m mypy --strict crates/xtalforge-python/python/xtalforge
   $guard -- bash -c 'cd docs && npm ci && npm run docs:build'
   ```

   The Python commands use the virtual environment that has the freshly built
   wheel installed. The docs link check is the same one the release job runs.
3. Decide the new version with section 5.1; bump the root `Cargo.toml`; run
   `scripts/sync-version.sh`.
4. Move `Unreleased` in `CHANGELOG.md` into the new version section with the
   date; update the parity matrix and section 6 below.
5. Commit and push everything; the working tree must be clean.
6. Tag the commit that passed the local gate: `git tag -a vX.Y.Z -m
   "xtalforge X.Y.Z"` and `git push origin vX.Y.Z`.
7. The `Release` workflow builds the three CLIs, creates the GitHub release,
   publishes PyPI/npm/crates.io from `ubuntu-24.04`, and deploys the docs in
   that order. It does not run tests.

## 6. Current state (update at every release)

- Version: `1.14.2` (published on 2026-11-18 on crates.io, PyPI, npm, the
  GitHub release and GitHub Pages after the local CI gate; `1.11.0`-`1.14.1`
  and earlier shipped on 2026-11-13/14). `1.14.2` is the validation and
  correctness patch: the full CoRE/QMOF/tmQM archives, real
  DFTB+/phonopy/MOFid/RASPA runs, the standardized/Niggli basis correction,
  the standalone DFTB+ geometry, the PXRD Debye-Waller reference and the
  split WASM package check. `1.14.1` closed the Phase 21 validation and
  packaging gaps: DScribe-matched SOAP/ACSF/MBTR, the PyTorch ONNX fixture,
  default Parquet/ONNX everywhere, and the dispatched ML verbs.
- Remote: https://github.com/jigonzalez930209/xtalforge (public). GitHub
  Actions are enabled (2026-11-08); only the tag-driven release workflow is
  kept. CI runs locally before each tag (section 5.4).
- Current phase: Phase 23 — Road to 2.0 (`docs/roadmap/phase-23-road-to-2.md`)
  together with Phase 24 — Strict validation
  (`docs/roadmap/phase-24-validation.md`), decided on 2026-12-10 after the
  full project review recorded at the top of Phase 23. Both run before
  Phase 22 — 2.0 redesign and freeze (`docs/roadmap/phase-22-v2.md`, target
  `2.0.0`), which starts only when they are complete. Phase 21 shipped as
  `1.14.0` and the validation gaps closed in `1.14.1`; `1.14.2` records the
  wider external campaign. The recorded DScribe
  fixtures, the PyTorch ONNX model and the ML verbs are part of the release.
  Phase 20 shipped as
  `1.13.0`; the prototype, rod and ionic radius tables are curated subsets and
  WASM checkpoints stay host-side.
  Phase 19 shipped as `1.12.0`; spglib magnetic golden data and fresh
  Zeo++/MOFid/RASPA e2e snapshots remain documented exceptions, and higher-
  symmetry mCIF asymmetric units are not expanded.
  Phase 18 shipped as `1.11.0`; process execution and scheduler probes stay
  host-side (parity exception), and the representative engine fixtures are not
  recorded external runs.
  Phase 17 shipped as `1.10.0`; the remaining documented follow-ups are Python
  progress callbacks for the profile refinements, fresh external
  Zeo++/MOFid/RASPA e2e snapshots, and the maintainer's npm token for the
  split-tier upload (the scripts are in the repository).
  Phase 16 — Workflows, provenance and high throughput shipped as `1.9.0`;
  YAML and in-memory WASM workflows closed its follow-ups in 1.10.0. The
  Parquet/Arrow dataset option remains open and documented.
  Phase 15 — Performance and scale shipped as `1.8.0`; streaming writers,
  download-on-first-use WASM data and the split npm tier publication scripts
  closed its follow-ups in 1.10.0.
  Phase 14 — Scientific completeness shipped as `1.7.0` with the diffraction,
  force-field, structure-operation, mesh and report work. Task 14.1.5
  (indexing-engine agreement and powder demo) and Task 14.2.6 (real DFTB+/xTB
  runs without local binaries/data) remain open and documented.
  Phase 13 — Ecosystem interoperability shipped as `1.6.0`.
  Phase 12 — Native bindings (`docs/roadmap/phase-12-native-api.md`) shipped
  as `1.5.0`: the Python `Structure` object API, typed result classes,
  no-`Any` stubs, NumPy input/output, batch helpers, the WASM `Structure`
  handle, typed scene/PXRD/mesh buffers, typed TS interfaces and worker/Node
  wrappers, with tests, docs and 7 parity rows. Tasks 12.1.4
  (progress/cancellation), 12.3.5 (optional threads) and 12.4.1 (tutorial,
  playground migration and measured parse-once benchmark) remain open and
  are documented as exceptions. Phase 11 is complete and released
  as `1.4.0`; Task 11.4.5 remains open. Phase 10 is complete and released as
  `1.3.0`; Tasks 10.5.7, 10.6.4 and 10.7.3-10.7.5 remain open. Phase 9 is
  complete and released as `1.2.0`; Task 9.7.2 remains open.
  Phases 0-8 are complete. Phase 8 — Agent and
  distribution (`docs/roadmap/phase-08-distribution.md`) delivered tasks
  8.1-8.7:
  the `xtalforge-agent` crate (verbs, session, diagnostics, change bursts,
  SVG/PNG renderer, MCP over stdio, skill documents), the open extension
  registries and `examples/plugin`, the Python ML bridge with the model cache,
  distribution metadata and package checks, benchmarks, robustness/limits
  tests, tutorials, the migration guide and the algorithm coverage page.
  Tasks 8.8.1 and 8.8.2 are done (stability policy, freeze test and parity
  closure). Task 8.8.3 published `v1.0.0-rc.1` and then the stable `v1.0.0`
  on 2026-11-10 after the fixes-only stabilization period: 13 crates on
  crates.io, 7 platform wheels plus an sdist on PyPI, `xtalforge-wasm` on npm,
  the CLI/hosted assets on the GitHub release and the docs on Pages. Task 8.9
  added the 3D playground and the end-to-end audit battery (`tests/e2e/`,
  `scripts/e2e.sh`): 68 Playwright checks against gemmi, spglib, ASE and NumPy
  references plus deterministic screenshot goldens. The 2026-11-11 functional
  audit (Tasks 8.9.6-8.9.7) fixed PXRD form factors, twisted bilayers,
  polymers, the SMILES embedder and disordered carbon, added the playground
  tour, and also fixed the supercell symmetry expansion and the Hall-only
  `is_p1` check. The remaining coverage notes are recorded in
  `docs/guide/audit.md`; Task 8.9.5 closed with `scripts/check-surfaces.sh`
  and the refinement, porosity and MOF browser checks. `v1.1.0` published
  Task 8.9 on 2026-11-11. Phases 1-7 are
  complete and released at `0.0.3`; the remaining reference gaps (held cell
  quantities and pressure in the optimizer, the PXRD/Rietveld profile
  simplifications, bond carrying in slabs, the curated MOF subset and others)
  are listed in `docs/roadmap/index.md` under "Known subsets". `0.0.2` carried the linked-cell neighbor search, grid-based
  P1/supercell deduplication and the Linux desktop/AppStream fix; `0.0.3`
  adds the full-corpus bond validation, periodic Franzblau rings, the CIF
  round-trip fields and lazy XYZ/XDATCAR trajectories.
  Phase 2 covers moyo integration, the space-group catalogue, the
  detect/asymmetrize/P1/set workflow, Wyckoff assignments, standardized and
  primitive cells, lattice reduction, subgroup enumeration and lowering,
  tolerance diagnostics, the Brillouin zone, layer/magnetic/molecular point
  groups, band paths and change of setting. Phase 3 covers the format
  registry, atomic writes, the extra formats, grids, trajectories,
  commands/document, selection/tracking, workspace/modules, view data, STL,
  project files, parameter presets and the editor demo. Phase 4 covers the
  Calculator API, native UFF/UFF4MOF, charges/Ewald, FIRE/L-BFGS, scans,
  vibrations/thermochemistry, EEQ, the preparation pipeline, engine
  writers/probes and the quantum adapter contract. Phase 5 covers PXRD,
  porosity, isosurfaces, net quotient graphs, the RCSR subset, merge/overlay,
  peaks, indexing, Le Bail/Pawley and the Rietveld phase fit. Phase 6 covers
  graphene, nanotubes, C60/C20, SMILES parsing/embedding, sketches, fragments,
  the net/structure and MOF builders, twists, ribbons, carbon surfaces and
  polymers. Phase 7 covers measured patterns/instrument, whole-range and
  structural refinement, cells/extinction, the automatic run and the powder
  surfaces. Phase 2-7 releases follow the `0.0.x` line.
- Phase 0 blockers: Tasks 0.6.3 (release workflow), 0.6.5 (name reservation)
  and 0.7.5 (docs deployment) completed with the `v0.0.1` release on
  2026-11-09. Tasks 0.8.1 to 0.8.5 (CI) remain open by maintainer decision on
  2026-11-08 because the runner cost was not wanted; the checks are run
  locally. The names were free on 2026-11-08 and are now reserved by the
  publication.
- Testing: integration tests live in `crates/<crate>/tests/` (AGENTS.md
  section 2.2). Shared vectors are in `tests/vectors/`, the curated corpus in
  `tests/corpus/`, the Crystal-Builder golden data in `tests/golden/`, and the
  external data sets in `tests/external/` (CoRE MOF 2019 and tmQM 2024
  subsets, with licenses and citations in their READMEs). The agent tests add
  the verb catalogue, session, diagnostics, MCP, skill, renderer, MCP JSON-RPC
  and the ML bridge golden data.
- Data policy: embedded bundles live inside the owning crate
  (`crates/<crate>/data/`) so `cargo package` carries them; the workspace
  `data/` holds canonical files, external bundles and repository-only assets.
  Loader: `xtalforge_core::data` (Task 0.2.3).
- Workspace members (Task 0.1.1, extended by later phases): `xtalforge-core`,
  `xtalforge-symmetry`, `xtalforge-io`, `xtalforge-commands`, `xtalforge-view`,
  `xtalforge-ff`, `xtalforge-analysis`, `xtalforge-build`, `xtalforge-mof`,
  `xtalforge-modules`, `xtalforge-agent`, `xtalforge-engines`,
  `xtalforge-generation`, `xtalforge-ml`, the facade
  `xtalforge`, `xtalforge-cli`, `xtalforge-python`, `xtalforge-wasm`, the test crate
  `xtalforge-testkit` and the unpublished example crate
  `xtalforge-plugin-example` under `examples/plugin`. Rust edition 2024, MSRV 1.89, license
  `MIT OR Apache-2.0` (`LICENSE-MIT`, `LICENSE-APACHE`).
- Decisions taken (2026-11-08): name `xtalforge`; symmetry through `moyo`
  (0.22, MIT OR Apache-2.0) behind our own types, subject to the audit in
  Task 0.3; reuse proven sci-form code by porting it (Task 0.4); the four
  surfaces are developed in parallel; VitePress docs from day one; license
  `MIT OR Apache-2.0` (confirmed by the maintainer on 2026-11-08, Task 0.1.3);
  the English-only rule is retired (2026-11-08), warnings are denied and
  warning-suppression attributes are forbidden (rule 10); commits are
  directory-scoped with `feat(scope):`/`ref(scope):` subjects and a
  hardest-to-easiest task list in the body (section 2.1).
- Decisions taken (2026-12-12): local builds, tests, benches and runs go
  through `scripts/resource-guard.sh` (Task 24.0.11) with an 8 GiB cgroup
  memory ceiling, zero swap and all CPUs. The 100 MB/s disk write cap proposed
  with the guard was dropped by the maintainer on 2026-12-12; the guard does
  not throttle or check disk use. The dev, test and bench profiles drop debug
  information and incremental state, and
  `scripts/check-safety.sh` rejects `unsafe` outside the documented pyo3 allow
  and explicit leak APIs.
- Facts verified on 2026-11-08: moyo's Niggli, Delaunay and Minkowski
  reductions exist but are crate-private (`pub(super)`); its standardization
  and symmetrization module is private but exposed through `MoyoDataset`;
  subgroup enumeration and Wyckoff tables are public; a WASM binding of moyo
  exists upstream (`moyo-wasm`). PORMAKE (vendored in Crystal-Builder) is MIT.
  COD sample CIFs are CC0. rietx (used by Crystal-Builder for powder
  refinement) is a separate Python project (https://github.com/yue-here/rietx).
- Known risks: see `docs/roadmap/index.md`.

## 7. Source map (where the reference behaviour lives)

| Topic | Reference implementation |
|---|---|
| Everything Crystal-Builder does | `/home/lestad/github/Crystal-Builder/xtal/` |
| Its design principles | `/home/lestad/github/Crystal-Builder/docs/PLAN.md` |
| CIF, cell, PXRD, porosity, MOF assembly, UFF, SMILES, rings, EEQ | `/home/lestad/github/sci-form/src/{materials,forcefield,rings,charges_eeq,smiles.rs,graph.rs,periodic.rs}` |
| Symmetry | `moyo` crate (https://github.com/spglib/moyo, docs https://docs.rs/moyo) |
| Powder refinement | rietx (https://github.com/yue-here/rietx) as used by `xtal/powder/bridge.py` |
| Test corpus | `Crystal-Builder/resources/samples/` (see its `PROVENANCE.md`) and `Crystal-Builder/tests/data/` |

## 8. Conventions

- Rust edition 2024. MSRV 1.89 (required by nalgebra 0.35; recorded as
  `rust-version` in `Cargo.toml` and tested in CI).
- Linear algebra: `nalgebra` 0.35 (the version used by moyo and sci-form).
- Units: Angstrom and degrees at every API boundary; radians internally; eV,
  eV/Angstrom, GPa at the boundary for energies, forces and stress.
- Fractional coordinates are `[f64; 3]`; wrapping into `[0, 1)` happens only
  where a function documents it.
- Errors: one `Error` enum per crate with `thiserror`, a stable `code()` string,
  converted at the bindings (Python exception classes, JS `Error.code`, CLI
  exit code and JSON error).
- Binding boundary: plain `serde` data structs, or opaque handles for large
  objects. JSON is the interchange format for the CLI and WASM.
- Long operations take a cancellation token and a progress callback.
- Commit messages: one directory per commit, `feat(<scope>): <summary>` or
  `ref(<scope>): <summary>`, with the completed tasks listed from hardest to
  easiest in the body (section 2.1).
