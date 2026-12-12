#!/usr/bin/env sh
# Verifies the resource guard is active and then execs the command.
#
# Usage: scripts/guard-verify.sh -- <command> [args...]
#
# The guard exports XTALFORGE_GUARD=1 and runs this script inside a cgroup
# scope with MemoryMax=8 GiB and MemorySwapMax=0. If the limits are missing
# the command is refused, so a failed scope setup can never run unguarded.
# CI runners and non-Linux hosts are the documented exceptions: they have no
# cgroup v2 and are covered by the hosted runner's own resource limits.
set -eu

if [ "$#" -gt 0 ] && [ "$1" = "--" ]; then
  shift
fi
if [ "$#" -eq 0 ]; then
  echo "guard-verify: no command given" >&2
  exit 2
fi

if [ "${XTALFORGE_GUARD:-}" = "1" ]; then
  if [ ! -r /proc/self/cgroup ]; then
    echo "guard-verify: XTALFORGE_GUARD is set but cgroup v2 is unavailable" >&2
    exit 125
  fi
  cgroup=$(sed -n 's/^0:://p' /proc/self/cgroup)
  if [ -z "$cgroup" ] || [ ! -d "/sys/fs/cgroup$cgroup" ]; then
    echo "guard-verify: cannot locate the cgroup v2 scope" >&2
    exit 125
  fi
  base="/sys/fs/cgroup$cgroup"
  maximum=$(cat "$base/memory.max" 2>/dev/null || echo max)
  case "$maximum" in
    max)
      echo "guard-verify: memory limit is not active (memory.max=max)" >&2
      exit 125
      ;;
    *)
      if ! [ "$maximum" -le 8589934592 ] 2>/dev/null; then
        echo "guard-verify: memory limit $maximum exceeds 8589934592 bytes" >&2
        exit 125
      fi
      ;;
  esac
  swap=$(cat "$base/memory.swap.max" 2>/dev/null || echo max)
  if [ "$swap" != "0" ]; then
    echo "guard-verify: swap limit is '$swap', expected 0" >&2
    exit 125
  fi
  exec "$@"
fi

# CI runners are already resource-bounded and release builds run on macOS and
# Windows, where cgroup v2 does not exist. Local Linux commands must be guarded.
if [ -n "${CI:-}" ] || [ ! -r /proc/self/cgroup ]; then
  exec "$@"
fi

echo "guard-verify: refusing to run outside the xtalforge resource guard." >&2
echo "guard-verify: run: scripts/resource-guard.sh -- <command>" >&2
exit 125
