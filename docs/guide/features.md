# Cargo features

The facade crate `xtalforge` is the crate applications depend on. Its features
are additive: enabling one never changes results, only which optional
capabilities are compiled. Every domain crate carries the same switches so a
downstream crate can be built directly with or without them.

| Feature | Default | Domains | Effect |
|---|---|---|---|
| `full` | yes | facade | Keeps the previous default surface: analysis, build, ff, MOF, engines, generation, ML (including ONNX and Parquet), modules and agent. Disable it for the base tier. |
| `parallel` | yes | core, io, symmetry, ff | Reserves Rayon for the parallel algorithms. The current algorithms are single-threaded and deterministic; the feature exists so builds can already opt out with `--no-default-features`. |
| `sci-form` | no | force fields | Links the published MIT crate `sci-form` 2.0.0 for in-process GFN0/GFN1/GFN2 (Task 4.10). The methods are molecular only; GFN2 returns forces and the registry lists `gfn0`, `gfn1` and `gfn2`. The CLI, Python wheel and full WASM package enable this feature, and the force-field operations accept an `engine` selector (`--engine` on the CLI). |
| `generation` | yes | facade | Re-exports `xtalforge-generation`: random, molecular and low-dimensional crystals, global search, prototypes and hypothetical MOFs; implies `mof`. |
| `ml` | yes | facade | Re-exports `xtalforge-ml`: crystal graphs, SOAP/ACSF/MBTR, MOF features, splits, imports, inference and active learning; implies `analysis`. |
| `ml-onnx` | yes | ML | Adds tract ONNX inference and the descriptor-based calculator. Included in `full`. |
| `ml-parquet` | yes | ML | Adds the Arrow/Parquet dataset container and the byte APIs. Included in `full`. |
| `external` | no | force fields | Reserved; the runtime engine probes and input writers for DFTB+, xTB and ORCA are always compiled and need no feature (Task 4.9). |
| `net` | no | remote data | Adds the blocking `ureq` HTTP client for OPTIMADE, COD and Materials Project fetches (Task 13.3). Parsing and WASM `fetch` do not need it. |
| `engines` | yes | Simulation engines | Re-exports `xtalforge-engines`: input sets, output parsers, electronic structure and scheduler scripts; implies `mof`. Part of `full`. |
| `mof-data` | no | MOF builder | Loads the full PORMAKE 0.2.3 bundle lazily (2,129 nets and 867 blocks) instead of the six-topology/eight-block curated subset. Adds gzip decoding only. |

## Building with and without defaults

```bash
cargo build -p xtalforge                     # default features (parallel)
cargo build -p xtalforge --no-default-features
cargo build -p xtalforge --features sci-form
cargo build -p xtalforge --all-features
```

## Rules for new features

1. Default features must depend only on pure Rust crates (AGENTS.md rule 3).
   Anything that needs a native library, a subprocess or a large embedded data
   set is opt-in.
2. A feature is documented in the facade crate docs and in this page in the
   same commit that introduces it.
3. The WASM build keeps heavy and external features disabled by default; the
   parity matrix records the exception when a capability cannot exist in the
   browser.
4. Features stay additive. Two features enabled together must behave like the
   union of their capabilities, never like a different code path that changes
   numeric output.
5. The default WASM package has a 5632 KiB budget, checked by
   `scripts/check-wasm-size.sh`. The hello-world build was about 41 KiB; the
   Phase 1 readers and builders brought it to about 438 KiB, symmetry to about
   813 KiB, and the Phase 3-7 surfaces (including the polymer/embedding code)
   and the agent session took the release package to 3943 KiB at 1.1.0.
   The Phase 9 core features took it to 4603 KiB at 1.2.0, the MOF
   platform plus usability work to 4964 KiB at 1.4.0 and the Phase 13
   formats/remote fetchers to 5301 KiB at 1.6.0 and the diffraction/MD/mesh
   surface to 5398 KiB at 1.7.0 and the workflow/provenance/dataset surface
   to 5606 KiB at 1.9.0, inside the 5632 KiB budget.

## Threaded WebAssembly

The default `xtalforge-wasm` package is single-threaded. A threaded build
needs a shared `WebAssembly.Memory`, `SharedArrayBuffer` and cross-origin
isolation headers from the host page; without them the module cannot start.
The Rust `parallel` feature is not enabled in the published WASM build, and
enabling it never changes a result: every parallel reduction uses a fixed
order, so the single-threaded and threaded paths agree.


## Split packages and cold start

`scripts/build-wasm-packages.sh` builds five packages: `core` (base plus the
structure handle, scene and mesh), `symmetry`, `analysis`, `build` and the full
`xtalforge-wasm`. The per-package budgets are in `scripts/check-wasm-size.sh`
(core 2048, symmetry 2944, analysis 3264, build 2496, full 5504 KiB).

`scripts/check-cli-start.sh` measures the cold `xtalforge info` path; the 1.8.0
median is about 5 ms against the 20 ms ceiling.
