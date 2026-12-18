#!/usr/bin/env bash
# Coverage floor (Task 24.0.8), full tier only.
set -u
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
cd "$ROOT" || exit 2
if [ ! -f target/coverage.json ]; then
  cargo llvm-cov -p xtalforge-core -p xtalforge-symmetry -p xtalforge-io \
    -p xtalforge-analysis -p xtalforge-ff -p xtalforge-mof --all-features \
    --summary-only --json --output-path target/coverage.json || exit 1
fi
if [ -x "$ROOT/.venv/bin/python" ]; then
  python_command="$ROOT/.venv/bin/python"
else
  python_command=python3
fi
exec "$python_command" scripts/reference/coverage.py
