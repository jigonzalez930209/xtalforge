#!/usr/bin/env bash
# Determinism gate (Task 24.14.4): repeats the shared surface reference cases
# with 1 and 4 worker threads and compares native CLI/Python against WASM.
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
PYTHON="${PYTHON:-$ROOT/.venv/bin/python}"
[ -x "$PYTHON" ] || PYTHON="$(command -v python3)"
OUT="$(mktemp -d)"
trap 'rm -rf "$OUT"' EXIT
cd "$ROOT"
if [ ! -x target/release/xtalforge ]; then
  cargo build --release -p xtalforge-cli >/dev/null
fi
for threads in 1 4; do
  for run in a b; do
    XTALFORGE_SURFACE_THREADS="$threads" "$PYTHON" tests/surfaces/cli_surface.py "$OUT/cli-${threads}-${run}.json"
    XTALFORGE_SURFACE_THREADS="$threads" "$PYTHON" tests/surfaces/python_surface.py "$OUT/python-${threads}-${run}.json"
  done
done
for run in a b; do
  node tests/surfaces/wasm_surface.mjs "$OUT/wasm-${run}.json"
done
"$PYTHON" tests/surfaces/determinism.py "$OUT"
cargo test -p xtalforge --test determinism --quiet
cargo test -p xtalforge-ff --test uff_parallel --quiet
