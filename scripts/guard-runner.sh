#!/usr/bin/env sh
# Cargo target runner for Linux host test, bench and run binaries.
#
# If the process is already inside the guard, guard-verify.sh confirms the
# limits and execs the binary. Otherwise the runner re-enters
# scripts/resource-guard.sh, so `cargo test` and `cargo run` cannot execute a
# prebuilt binary outside the cgroup. CI and non-Linux hosts pass through.
set -eu
SCRIPT_DIR=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)

if [ "${XTALFORGE_GUARD:-}" = "1" ] || [ -n "${CI:-}" ] || [ ! -r /proc/self/cgroup ]; then
  exec "$SCRIPT_DIR/guard-verify.sh" -- "$@"
fi
exec "$SCRIPT_DIR/resource-guard.sh" --quiet -- "$@"
