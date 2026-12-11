#!/usr/bin/env bash
# Assertion-strength lint (Task 24.0.5); runs in scripts/gate.sh.
set -u
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/.." && pwd)"
cd "$ROOT" || exit 2
if [ -x "$ROOT/.venv/bin/python" ]; then
  python_command="$ROOT/.venv/bin/python"
elif command -v python3 >/dev/null 2>&1; then
  python_command=python3
else
  python_command=python
fi
exec "$python_command" scripts/reference/check-test-strength.py "$@"
