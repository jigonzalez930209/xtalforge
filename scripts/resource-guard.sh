#!/usr/bin/env bash
# Runs a command inside a cgroup with a hard memory ceiling and no swap.
#
# Defaults: 8 GiB RAM, no swap, all CPUs available. Incremental compilation is
# disabled and scripts/check-safety.sh runs before the command. Disk use is
# not throttled or checked; the build profiles keep artifacts small.
#
# Usage:
#   scripts/resource-guard.sh [--quiet] -- <command> [args...]
#   scripts/resource-guard.sh --help
#
# The guard requires Linux, cgroup v2 and a working systemd user manager. It
# refuses to run when the scope does not expose memory.max <= 8 GiB and
# memory.swap.max=0, so a failed setup can never run unguarded. CI runners
# (CI set) and non-Linux hosts are the documented exception in the wrappers;
# release jobs run on resource-bounded hosted runners.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
MEMORY_MAX=8589934592
QUIET=0

usage() {
  awk 'NR == 1 { next } /^set -euo pipefail$/ { exit } { sub(/^# ?/, ""); print }' "${BASH_SOURCE[0]}"
}

while [ "$#" -gt 0 ]; do
  case "$1" in
    --quiet) QUIET=1; shift ;;
    -h|--help) usage; exit 0 ;;
    --) shift; break ;;
    *)
      echo "resource-guard: unknown option $1 (options must precede --)" >&2
      exit 2
      ;;
  esac
done

if [ "$#" -eq 0 ]; then
  echo "resource-guard: no command given" >&2
  echo "usage: scripts/resource-guard.sh [--quiet] -- <command> [args...]" >&2
  exit 2
fi

if [ "$(uname -s 2>/dev/null || echo unknown)" != "Linux" ]; then
  echo "resource-guard: the cgroup guard is only available on Linux" >&2
  exit 125
fi
if ! command -v systemd-run >/dev/null 2>&1; then
  echo "resource-guard: systemd-run was not found; install systemd and enable the user manager" >&2
  exit 125
fi
if [ ! -r /proc/self/cgroup ]; then
  echo "resource-guard: cgroup v2 is not mounted at /sys/fs/cgroup" >&2
  exit 125
fi

cgroup=$(sed -n 's/^0:://p' /proc/self/cgroup)
if [ -z "$cgroup" ]; then
  echo "resource-guard: the shell is not in a cgroup v2 hierarchy" >&2
  exit 125
fi
manager_cgroup=$(systemctl show "user@$(id -u).service" -p ControlGroup --value 2>/dev/null || true)
if [ -n "$manager_cgroup" ] && [ -r "/sys/fs/cgroup$manager_cgroup/cgroup.controllers" ]; then
  controllers=$(cat "/sys/fs/cgroup$manager_cgroup/cgroup.controllers" 2>/dev/null || true)
else
  controllers=$(cat "/sys/fs/cgroup$cgroup/cgroup.controllers" 2>/dev/null || true)
fi
case " $controllers " in
  *" memory "*) ;;
  *)
    echo "resource-guard: the memory controller is not delegated to the user manager" >&2
    echo "resource-guard: see docs/guide/resource-guard.md (systemd delegation)" >&2
    exit 125
    ;;
esac

# The safety check is read-only and runs before any code is compiled or run.
if ! safety=$("$SCRIPT_DIR/check-safety.sh" "$ROOT" 2>&1); then
  printf '%s\n' "$safety" >&2
  echo "resource-guard: safety check failed; refusing to run the command" >&2
  exit 1
fi

export XTALFORGE_GUARD=1
export CARGO_INCREMENTAL=0
export RUSTC_WRAPPER="$SCRIPT_DIR/guard-rustc.sh"
export RUSTDOC="$SCRIPT_DIR/guard-rustdoc.sh"
# A workspace wrapper or a config-environment override must not replace the
# guard's compiler wrapper.
unset RUSTC_WORKSPACE_WRAPPER 2>/dev/null || true
unset CARGO_BUILD_RUSTC_WRAPPER 2>/dev/null || true
unset CARGO_BUILD_RUSTDOC 2>/dev/null || true

if [ "$QUIET" -eq 0 ]; then
  echo "resource-guard: memory<=8 GiB, swap=0, CPU unlimited" >&2
fi

exec systemd-run --user --scope --quiet --collect \
  -p "MemoryMax=$MEMORY_MAX" \
  -p MemorySwapMax=0 \
  -- "$SCRIPT_DIR/guard-verify.sh" -- "$@"
