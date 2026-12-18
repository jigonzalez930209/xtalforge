"""Coverage floor check (Task 24.0.8).

Reads the llvm-cov JSON report and the committed floor. The floor starts at
the measured value and may only rise; the six scientific crates aim at 85 %
lines. Run from `scripts/reference/check-coverage.sh` in the `full` tier.

    cargo llvm-cov -p xtalforge-core ... --summary-only --json \
        --output-path target/coverage.json
    python scripts/reference/coverage.py
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REPORT = ROOT / "target" / "coverage.json"
FLOOR = ROOT / "tests" / "reference" / "coverage-floor.json"
CRATES = (
    "xtalforge-core",
    "xtalforge-symmetry",
    "xtalforge-io",
    "xtalforge-analysis",
    "xtalforge-ff",
    "xtalforge-mof",
)


def aggregate(report: dict) -> dict[str, float]:
    totals: dict[str, list[int]] = {}
    for data in report.get("data", []):
        for file in data.get("files", []):
            name = file.get("filename", "")
            crate = next((crate for crate in CRATES if f"/crates/{crate}/" in name), None)
            if crate is None:
                continue
            summary = file.get("summary", {}).get("lines", {})
            covered = int(summary.get("covered", 0))
            count = int(summary.get("count", 0))
            totals.setdefault(crate, [0, 0])
            totals[crate][0] += covered
            totals[crate][1] += count
    return {
        crate: (100.0 * values[0] / values[1] if values[1] else 0.0)
        for crate, values in totals.items()
    }


def main() -> int:
    if not REPORT.is_file():
        print(f"missing {REPORT.relative_to(ROOT)}; run cargo llvm-cov", file=sys.stderr)
        return 1
    floor = json.loads(FLOOR.read_text()) if FLOOR.is_file() else {"crates": {}}
    measured = aggregate(json.loads(REPORT.read_text()))
    errors = 0
    for crate in CRATES:
        value = measured.get(crate)
        if value is None:
            print(f"MISSING coverage for {crate}", file=sys.stderr)
            errors += 1
            continue
        expected = floor["crates"].get(crate)
        if expected is None:
            print(f"NEW CRATE {crate}: {value:.2f} % (record it in the floor)")
            errors += 1
        elif value + 0.05 < expected:
            print(
                f"COVERAGE DROP {crate}: {value:.2f} % < floor {expected:.2f} %",
                file=sys.stderr,
            )
            errors += 1
        else:
            print(f"ok {crate}: {value:.2f} % (floor {expected:.2f} %)")
    if errors == 0:
        print("coverage floors hold")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
