#!/usr/bin/env bash
# Self-test for scripts/check-safety.sh and the resource guard wrappers.
#
# The cgroup cases run only when a systemd user scope is available; the safety
# and wrapper-refusal cases run everywhere. Run it directly:
#   scripts/tests/run-guard-selftest.sh
set -u

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
SAFETY="$SCRIPT_DIR/../check-safety.sh"
GUARD="$SCRIPT_DIR/../resource-guard.sh"
VERIFY="$SCRIPT_DIR/../guard-verify.sh"
RUSTC_WRAPPER="$SCRIPT_DIR/../guard-rustc.sh"
RUNNER="$SCRIPT_DIR/../guard-runner.sh"
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
failures=0

pass() { echo "ok - $1"; }
fail() {
  echo "FAIL - $1"
  failures=$((failures + 1))
}

pass_case() {
  local label="$1" root="$2"
  if "$SAFETY" "$root" >"$tmp/safety-pass.log" 2>&1; then
    pass "$label"
  else
    fail "$label (expected success)"
    sed 's/^/    /' "$tmp/safety-pass.log"
  fi
}

fail_case() {
  local label="$1" root="$2" needle="$3"
  if "$SAFETY" "$root" >"$tmp/safety-fail.log" 2>&1; then
    fail "$label (expected failure)"
  elif ! grep -q -F -- "$needle" "$tmp/safety-fail.log"; then
    fail "$label (missing message: $needle)"
    sed 's/^/    /' "$tmp/safety-fail.log"
  else
    pass "$label"
  fi
}

mkdir -p "$tmp/safe"
printf 'pub fn ok() -> u32 { 42 }\n' >"$tmp/safe/lib.rs"
pass_case "safe Rust passes" "$tmp/safe"

mkdir -p "$tmp/unsafe"
printf 'pub fn bad() { unsafe { core::hint::unreachable_unchecked() } }\n' >"$tmp/unsafe/lib.rs"
fail_case "unsafe block is rejected" "$tmp/unsafe" "UNSAFE CODE"

mkdir -p "$tmp/allow"
printf '#![allow(unsafe_code)]\npub fn ok() {}\n' >"$tmp/allow/lib.rs"
fail_case "allow(unsafe_code) outside pyo3 is rejected" "$tmp/allow" "UNSAFE ALLOW outside"

mkdir -p "$tmp/pyo3/crates/xtalforge-python/src"
printf '#![allow(unsafe_code)]\npub fn ok() {}\n' >"$tmp/pyo3/crates/xtalforge-python/src/lib.rs"
pass_case "the documented pyo3 allow is accepted" "$tmp/pyo3"

mkdir -p "$tmp/leak"
printf 'pub fn leak() { let _ = Box::leak(Box::new(1)); }\n' >"$tmp/leak/lib.rs"
fail_case "Box::leak is rejected" "$tmp/leak" "EXPLICIT LEAK API"

mkdir -p "$tmp/forget"
printf 'pub fn forget() { std::mem::forget(String::new()); }\n' >"$tmp/forget/lib.rs"
fail_case "mem::forget is rejected" "$tmp/forget" "EXPLICIT LEAK API"

if "$GUARD" --help >/dev/null 2>&1; then pass "guard --help succeeds"; else fail "guard --help succeeds"; fi
if "$GUARD" >/dev/null 2>&1; then fail "guard rejects a missing command"; else
  [ "$?" -eq 2 ] && pass "guard rejects a missing command" || fail "guard rejects a missing command"
fi
if "$GUARD" --unknown >/dev/null 2>&1; then fail "guard rejects unknown options"; else
  [ "$?" -eq 2 ] && pass "guard rejects unknown options" || fail "guard rejects unknown options"
fi

if [ "$(uname -s 2>/dev/null || echo unknown)" = "Linux" ]; then
  if env -u CI -u XTALFORGE_GUARD "$VERIFY" -- true >/dev/null 2>&1; then
    fail "guard-verify refuses an unguarded local command"
  else
    [ "$?" -eq 125 ] && pass "guard-verify refuses an unguarded local command" \
      || fail "guard-verify refuses an unguarded local command"
  fi
  if CI=1 "$VERIFY" -- true >/dev/null 2>&1; then
    pass "guard-verify allows a CI command"
  else
    fail "guard-verify allows a CI command"
  fi
  if env -u CI -u XTALFORGE_GUARD "$RUSTC_WRAPPER" true >/dev/null 2>&1; then
    fail "the rustc wrapper refuses an unguarded compile"
  else
    [ "$?" -eq 125 ] && pass "the rustc wrapper refuses an unguarded compile" \
      || fail "the rustc wrapper refuses an unguarded compile"
  fi

  if command -v systemd-run >/dev/null 2>&1 \
     && systemd-run --user --scope --quiet true >/dev/null 2>&1; then
    limits=$("$GUARD" --quiet -- sh -c '
      cg=$(sed -n "s/^0:://p" /proc/self/cgroup)
      cat "/sys/fs/cgroup$cg/memory.max"
      cat "/sys/fs/cgroup$cg/memory.swap.max"
    ' 2>/dev/null) || limits=""
    if [ "$limits" = "8589934592
0" ]; then
      pass "the guard applies 8 GiB and no swap"
    else
      fail "the guard applies 8 GiB and no swap (got: ${limits:-no output})"
    fi
    cpu_max=$("$GUARD" --quiet -- sh -c '
      cg=$(sed -n "s/^0:://p" /proc/self/cgroup)
      cat "/sys/fs/cgroup$cg/cpu.max" 2>/dev/null || echo max
    ' 2>/dev/null) || cpu_max=""
    case "$cpu_max" in
      max*) pass "the guard leaves the CPU unquotaed" ;;
      *) fail "the guard leaves the CPU unquotaed (got: ${cpu_max:-no output})" ;;
    esac
    runner_limits=$(env -u CI "$RUNNER" sh -c '
      cg=$(sed -n "s/^0:://p" /proc/self/cgroup)
      cat "/sys/fs/cgroup$cg/memory.max"
    ' 2>/dev/null) || runner_limits=""
    if [ "$runner_limits" = "8589934592" ]; then
      pass "the runner re-enters the guard"
    else
      fail "the runner re-enters the guard (got: ${runner_limits:-no output})"
    fi
  else
    echo "skip - systemd user scope is not available; cgroup cases skipped"
  fi
fi

if [ "$failures" -ne 0 ]; then
  echo "FAILED: $failures guard self-test case(s)"
  exit 1
fi
echo "OK: guard self-test passed"
