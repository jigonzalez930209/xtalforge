#!/usr/bin/env bash
# Mutation analysis (Task 24.0.8), full tier only.
#
# The file list is the numeric core named by the task; every surviving mutant
# must be killed or recorded in tests/reference/mutants.md.
set -u
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
cd "$ROOT" || exit 2

if ! command -v cargo-mutants >/dev/null 2>&1; then
  echo "cargo-mutants is not installed; cargo install cargo-mutants" >&2
  exit 1
fi

files=(
  crates/xtalforge-core/src/lattice.rs
  crates/xtalforge-core/src/p1.rs
  crates/xtalforge-core/src/neighbors.rs
  crates/xtalforge-core/src/bonding.rs
  crates/xtalforge-symmetry/src/dataset.rs
  crates/xtalforge-symmetry/src/reduction.rs
  crates/xtalforge-analysis/src/pxrd.rs
  crates/xtalforge-analysis/src/porosity.rs
  crates/xtalforge-ff/src/uff/model.rs
  crates/xtalforge-ff/src/charges/ewald.rs
  crates/xtalforge-ff/src/optimize/eos.rs
  crates/xtalforge-ff/src/mechanics.rs
  crates/xtalforge-mof/src/platform/adsorption/gcmc.rs
)

mkdir -p target/mutants
status=0
for file in "${files[@]}"; do
  [ -f "$file" ] || continue
  echo "== $file"
  cargo mutants --in-place --file "$file" --json > "target/mutants/$(basename "$file").json" || status=1
done
python_command=python3
[ -x "$ROOT/.venv/bin/python" ] && python_command="$ROOT/.venv/bin/python"
"$python_command" - <<'PY'
import json
from pathlib import Path
root = Path("target/mutants")
findings = []
for path in sorted(root.glob("*.json")):
    try:
        data = json.loads(path.read_text())
    except json.JSONDecodeError:
        findings.append(f"{path.name}: unreadable report")
        continue
    for mutant in data.get("mutants", []):
        if mutant.get("status") in {"Survived", "Missed"}:
            findings.append(f"{path.name}: {mutant.get('mutant', 'unknown')}")
print(f"surviving mutants: {len(findings)}")
for finding in findings:
    print(finding)
raise SystemExit(1 if findings else 0)
PY
exit "$status"
