#!/usr/bin/env bash
# Reports the exact reference environment (Task 24.0.1).
#
# Usage: scripts/reference/check-env.sh [--strict] [--check]
#   --strict  exit 1 when a required tool or version is missing
#   --check   also regenerate the committed reference fixtures in check mode
#
# The default mode always exits 0 after printing the table so the `ci` tier
# can record missing optional tools; `--strict` is what the `full` tier uses.
set -u

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
cd "$ROOT" || exit 2

strict=0
check=0
for argument in "$@"; do
  case "$argument" in
    --strict) strict=1 ;;
    --check) check=1 ;;
    -h|--help) sed -n '2,10p' "$0" | sed 's/^# \{0,1\}//'; exit 0 ;;
    *) echo "check-env.sh: unknown argument: $argument" >&2; exit 2 ;;
  esac
done

if [ -x "$ROOT/.venv/bin/python" ]; then
  python_command="$ROOT/.venv/bin/python"
elif command -v python3 >/dev/null 2>&1; then
  python_command=python3
else
  python_command=python
fi
export PATH="$ROOT/.venv/bin:$ROOT/target/debug:$ROOT/target/release:$PATH"

missing=0
rows=0

package() {
  local distribution=$1
  local version
  version=$("$python_command" - "$distribution" <<'PY' 2>/dev/null
import importlib.metadata, sys
try:
    print(importlib.metadata.version(sys.argv[1]))
except importlib.metadata.PackageNotFoundError:
    raise SystemExit(1)
PY
) || version=""
  rows=$((rows + 1))
  if [ -z "$version" ]; then
    printf '%-24s MISSING (expected per environment.yml)\n' "$distribution"
    missing=$((missing + 1))
  else
    printf '%-24s %s\n' "$distribution" "$version"
  fi
}

program() {
  local name=$1
  local command=$2
  local path
  path=$(command -v "$name" 2>/dev/null || true)
  rows=$((rows + 1))
  if [ -z "$path" ]; then
    printf '%-24s MISSING (expected %s)\n' "$name" "$command"
    missing=$((missing + 1))
    return
  fi
  local version
  version=$(bash -c "$command" 2>&1 | head -n 1 | cut -c1-60)
  printf '%-24s %s (%s)\n' "$name" "$version" "$path"
}

echo "== Python reference libraries =="
package gemmi
package spglib
package ase
package matscipy
package pymatgen
package pymatgen-analysis-defects
package phonopy
package seekpath
package cctbx-base
package dscribe
package rdkit
package pyxtal
package icet
package mofchecker
package pormake
package onnxruntime
package pyarrow
package jsonschema
package mcp
package trimesh

echo
echo "== External programs =="
program xtalforge "xtalforge --version"
program obabel "obabel -V"
program dftb+ "dftb+ --version"
program xtb "xtb --version"
program raspa2 "raspa2 --help"
program network "network -h"
program lmp "lmp -h"
program mofid "$python_command -c 'import mofid; print(\"ok\")'"
program julia "julia --version"
program gltf-validator "gltf_validator --version"
program gsas2 "$python_command -c 'import GSASII; print(\"ok\")'"

echo
echo "rows: $rows, missing: $missing"
if [ "$check" -eq 1 ]; then
  echo
  echo "== Reference fixture check =="
  found=0
  while IFS= read -r generator; do
    found=1
    case "$generator" in
      */materials/generate.py) continue ;;
    esac
    "$python_command" "$generator" --check || missing=$((missing + 1))
  done < <(find scripts/reference -mindepth 2 -name generate.py | sort)
  if [ "$found" -eq 0 ]; then
    echo "no generators found"
    missing=$((missing + 1))
  fi
fi

if [ "$strict" -eq 1 ] && [ "$missing" -ne 0 ]; then
  echo "check-env.sh: $missing required entries are missing" >&2
  exit 1
fi
exit 0
