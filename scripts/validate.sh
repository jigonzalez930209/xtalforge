#!/usr/bin/env bash
# Validation driver (Task 24.0.6). Forwards to scripts/reference/validate.py.
#
#   scripts/validate.sh --tier unit|ci|full|campaign [--domain <name>]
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
"$python_command" scripts/reference/validate.py "$@"
status=$?
if [ "$status" -eq 0 ]; then
  "$python_command" scripts/reference/report.py
fi
exit "$status"
