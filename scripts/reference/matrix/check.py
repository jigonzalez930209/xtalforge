"""Checks the validation matrix against the real exports (Task 24.0.4).

Fails when:
  * an exported capability has no row;
  * a row names a capability that no longer exists;
  * a row is missing an oracle, reference, material set, metric or tolerance;
  * a `done` row has no existing test file;
  * the rendered page differs from the JSON matrix.

Read-only: run ``build.py`` to regenerate after a reviewed export change.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import build  # noqa: E402
import inventory  # noqa: E402

ROOT = inventory.ROOT
MATRIX = ROOT / "tests" / "reference" / "matrix.json"
REQUIRED = ("oracle", "reference", "material_set", "metric", "tolerance", "unit", "tier", "status")


def main() -> int:
    if not MATRIX.is_file():
        print(f"missing {MATRIX.relative_to(ROOT)}; run build.py", file=sys.stderr)
        return 1
    document = json.loads(MATRIX.read_text())
    rows = document.get("capabilities")
    if not isinstance(rows, list):
        print("matrix.json has no capabilities array", file=sys.stderr)
        return 1
    keys = {row.get("capability") for row in rows}
    exported = inventory.inventory()
    missing = sorted(exported - keys)
    extra = sorted(keys - exported)
    errors = 0
    for capability in missing:
        print(f"MISSING ROW: {capability}", file=sys.stderr)
        errors += 1
    for capability in extra:
        print(f"STALE ROW: {capability}", file=sys.stderr)
        errors += 1
    for row in rows:
        capability = row.get("capability", "?")
        for field in REQUIRED:
            if field not in row:
                print(f"{capability}: missing field {field}", file=sys.stderr)
                errors += 1
        tolerance = row.get("tolerance")
        if not isinstance(tolerance, (int, float)) or tolerance <= 0:
            print(f"{capability}: tolerance must be positive", file=sys.stderr)
            errors += 1
        if not row.get("oracle"):
            print(f"{capability}: no oracle level", file=sys.stderr)
            errors += 1
        if row.get("status") not in {"todo", "wip", "done"}:
            print(f"{capability}: invalid status {row.get('status')}", file=sys.stderr)
            errors += 1
        if row.get("status") == "done":
            test = row.get("test") or ""
            if not test or not (ROOT / test).is_file():
                print(f"{capability}: done row has no existing test file ({test!r})", file=sys.stderr)
                errors += 1
    expected = build.render(document)
    rendered = build.RENDERED
    if not rendered.is_file() or rendered.read_text() != expected:
        print("docs/guide/validation-matrix.md is stale; run build.py", file=sys.stderr)
        errors += 1
    done = sum(1 for row in rows if row.get("status") == "done")
    if errors == 0:
        print(f"OK: {len(rows)} capabilities, {done} done, {len(rows) - done} pending")
        return 0
    print(f"FAIL: {errors} matrix errors", file=sys.stderr)
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
