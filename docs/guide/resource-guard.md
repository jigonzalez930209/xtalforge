# Resource guard and build hygiene

Every local build, test, benchmark and run of this repository goes through
`scripts/resource-guard.sh`. The script starts the command inside a cgroup v2
scope with a hard memory ceiling, no swap and all CPUs available. It runs the
source safety check first and refuses to start when the scope cannot prove the
limits are active.

The cgroup keeps a long validation or test run from taking over the machine's
memory, and the build profiles below keep the artifact tree small. The guard
is a development discipline, not a sandbox against a determined operator.

## Limits

| Resource | Policy |
|---|---|
| Memory | 8 GiB hard ceiling per guarded command (`MemoryMax=8589934592`) |
| Swap | Disabled for the scope (`MemorySwapMax=0`) |
| CPU | No quota and no job cap; the command can use every core |
| Disk use | Not throttled or checked |
| Incremental compilation | Disabled (`CARGO_INCREMENTAL=0`) |
| Build debug info | Off in the `dev`, `test` and `bench` profiles |
| Unsafe code | Only the documented `xtalforge-python` `allow(unsafe_code)` is accepted |
| Explicit leaks | `mem::forget`, `Box::leak`, `into_raw` and `ManuallyDrop` are rejected |

The disk bandwidth limit proposed on 2026-12-12 was dropped by the maintainer.
The guard does not rate-limit or check reads and writes; build space is kept
small by the profiles below.

## Usage

Put `--` between the guard options and the command:

```bash
scripts/resource-guard.sh -- cargo test --workspace --all-features
scripts/resource-guard.sh -- cargo run -p xtalforge-cli -- --help
scripts/resource-guard.sh -- cargo bench -p xtalforge-core
scripts/resource-guard.sh -- bash -c 'cd docs && npm run docs:build'
```

`--quiet` suppresses the summary line. It is used by the Cargo runner so test
output stays clean:

```bash
scripts/resource-guard.sh --quiet -- python -m pytest
```

The guard is the only supported entry point for commands that compile or run
repository code; `scripts/gate.sh` and the pre-commit hook call it for you.
`cargo` is not a wrapper around itself: prefix builds with the guard. The Cargo
runner below protects test and run binaries even when the artifacts are
already built.

## What the guard sets

Inside the scope the guard exports:

- `XTALFORGE_GUARD=1`, the marker checked by the wrappers;
- `CARGO_INCREMENTAL=0`;
- `RUSTC_WRAPPER=scripts/guard-rustc.sh`, so every compiler invocation is
  checked again;
- `RUSTDOC=scripts/guard-rustdoc.sh`, so doc builds and doctests are checked.

Nested Cargo invocations made by maturin, wasm-pack or a build script inherit
those variables. `scripts/guard-verify.sh` reads `memory.max` and
`memory.swap.max` from the process cgroup and exits 125 when the scope does not
have the 8 GiB ceiling and zero swap. A failed scope setup therefore cannot run
a command unguarded.

## Cargo runner

`.cargo/config.toml` routes Linux host test, bench and `cargo run` binaries
through `scripts/guard-runner.sh`. If Cargo starts a binary outside the guard,
the runner re-enters `scripts/resource-guard.sh`; if the process is already
guarded, it verifies the limits and execs the binary. This covers the case
where `cargo test` finds up-to-date artifacts and would otherwise skip the
compiler.

The runner is configured for the Linux target only. CI sets `CI`; the runner
and `guard-verify.sh` treat that as the documented escape for hosted runners.
macOS and Windows have no cgroup v2, so the release workflow builds there
without the guard. Those runners are already resource-bounded by the platform.

## Safety rules

`scripts/check-safety.sh` runs before every guarded command and is also part of
`scripts/check-rules.sh`. It rejects:

- any `unsafe` block, function, impl, trait or extern block;
- `allow(unsafe_code)` or `expect(unsafe_code)` outside
  `crates/xtalforge-python/src/lib.rs`, whose pyo3 macros need the documented
  local relaxation;
- `mem::forget`, `Box::leak`, `Vec::leak`, `String::leak`, `Box::into_raw`,
  `Rc::into_raw`, `Arc::into_raw`, `CString::into_raw`, `OsString::into_raw`
  and `ManuallyDrop`.

The workspace lints independently deny `unsafe_code`, `warnings`,
`missing_docs` and `clippy::mem_forget`. The source check is the backstop for a
relaxed lint or a leak-prone API that the compiler would accept.

## Build space

The workspace profiles in `Cargo.toml` keep artifacts small:

```toml
[profile.dev]
debug = false
incremental = false

[profile.test]
debug = false
incremental = false

[profile.bench]
debug = false
incremental = false

[profile.release]
debug = false
incremental = false
```

`debug = false` makes Cargo pass `-C strip=debuginfo`; no debug information is
written. `incremental = false` removes the `target/debug/incremental` tree from
new builds. The guard also exports `CARGO_INCREMENTAL=0`, which covers the
separate `fuzz/` workspace and any nested Cargo invocation.

Changing the profiles does not delete the old artifacts. If you want to reclaim
the space used by builds made before this policy, run the cleanup once:

```bash
scripts/resource-guard.sh -- cargo clean
```

After that, normal builds stay in the smaller profile and no periodic cleanup
task is needed. A release build can still be stripped further at the packaging
step if a platform requires it; the workspace does not strip symbols by
default, so backtraces remain usable.

## Prerequisites

The guard needs:

- Linux with cgroup v2 mounted at `/sys/fs/cgroup`;
- a running systemd user manager;
- the `memory` controller delegated to the user manager.

Check the last point with:

```bash
systemctl show "user@$(id -u).service" -p DelegateControllers
cgroup=$(sed -n 's/^0:://p' /proc/self/cgroup)
cat "/sys/fs/cgroup$cgroup/cgroup.controllers"
```

Both outputs must contain `memory`. On a machine where the user manager does not
delegate it, add a drop-in and log back in:

```ini
# sudo systemctl edit user@.service
[Service]
Delegate=pids memory cpu
```

Then `sudo systemctl daemon-reload` and start a new login session. The `io`
controller is not needed because disk bandwidth is not throttled.

If `systemd-run --user` is unavailable, the guard fails with exit 125 instead
of running the command without a memory limit. Use a machine or container with
a systemd user session; do not bypass the guard for a long build.

## Troubleshooting

| Symptom | Cause and fix |
|---|---|
| `guard-verify: refusing to run outside...` | The command was compiled or run without the guard. Prefix it with `scripts/resource-guard.sh --`. |
| `guard-verify: memory limit is not active` | The user manager did not apply `MemoryMax`. Check the `memory` controller delegation above. |
| `systemd-run: ... Failed to connect to user scope bus` | No systemd user manager in this session. Log in through systemd or use a VM/container that provides one. |
| The scope is OOM-killed | 8 GiB is the hard ceiling. Lower `CARGO_BUILD_JOBS` for that command (for example `CARGO_BUILD_JOBS=8 scripts/resource-guard.sh -- ...`) or build fewer packages; the guard does not cap CPU. |
| `UNSAFE CODE` or `EXPLICIT LEAK API` | `scripts/check-safety.sh` found a forbidden construct. Fix the source; do not relax the check. |

## Verification

```bash
scripts/tests/run-guard-selftest.sh   # safety checker, wrappers and limits
scripts/check-safety.sh               # the source audit alone
scripts/check-rules.sh                # all repository rules, including safety
```

The self-test exercises the cgroup cases only when a systemd user scope is
available and skips them otherwise. The guard is part of
[Task 24.0.11](../roadmap/phase-24-validation.md).
