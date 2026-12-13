"""CrystalNN exact coordination campaign against pymatgen (Task 24.4.4)."""

from __future__ import annotations

import argparse
import glob
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

ROOT = common.ROOT
OUTPUT = ROOT / "tests" / "reference" / "materials" / "crystal_nn_exact.json"
MAX_ATOMS = 200
CUTOFF = 7.0


def case(path: str) -> dict:
    import warnings

    import xtalforge
    from pymatgen.analysis.local_env import CrystalNN
    from pymatgen.core import Structure

    warnings.filterwarnings("ignore")
    label = str(Path(path).resolve().relative_to(ROOT))
    entry: dict = {
        "path": label,
        "atoms": 0,
        "status": "ok",
        "expected": None,
        "actual": None,
        "mismatches": None,
    }
    try:
        text = Path(path).read_text(encoding="utf-8")
        document = xtalforge.read_structure(text, "cif")
    except Exception as error:  # noqa: BLE001 - the campaign records the failure
        entry["status"] = "read_failed"
        entry["error"] = str(error)[:120]
        return entry
    p1 = document["p1"]
    entry["atoms"] = int(p1["n_atoms"])
    if p1["n_atoms"] > MAX_ATOMS:
        entry["status"] = "skipped_large"
        return entry
    if any(value < 0.999 for value in p1["occupancy"]):
        entry["status"] = "skipped_disorder"
        return entry
    try:
        structure = Structure(
            lattice=document["lattice"]["matrix"],
            species=p1["elements"],
            coords=p1["frac"],
            coords_are_cartesian=False,
        )
        expected = [len(neighbors) for neighbors in CrystalNN().get_all_nn_info(structure)]
        actual = [
            xtalforge.coordination(text, index, strategy="crystalnn_exact")["number"]
            for index in range(p1["n_atoms"])
        ]
    except Exception as error:  # noqa: BLE001 - the campaign records the failure
        entry["status"] = "failed"
        entry["error"] = str(error)[:120]
        return entry
    entry["expected"] = expected
    entry["actual"] = actual
    entry["mismatches"] = sum(a != b for a, b in zip(expected, actual))
    if entry["mismatches"]:
        entry["status"] = "mismatch"
    return entry


def summarise(cases: list[dict]) -> dict:
    return {
        "total": len(cases),
        "match": sum(case["status"] == "ok" for case in cases),
        "mismatch": sum(case["status"] == "mismatch" for case in cases),
        "failed": sum(case["status"] == "failed" for case in cases),
        "read_failed": sum(case["status"] == "read_failed" for case in cases),
        "skipped_large": sum(case["status"] == "skipped_large" for case in cases),
        "skipped_disorder": sum(case["status"] == "skipped_disorder" for case in cases),
        "mismatched_sites": sum(case.get("mismatches") or 0 for case in cases),
    }


def document(cases: list[dict]) -> dict:
    return {
        "schema_version": 1,
        "generator": "scripts/reference/materials/crystal_nn_exact.py",
        "source": "tests/materials and tests/external/core_mof",
        "tool_versions": common.versions("pymatgen", "xtalforge"),
        "cutoff": CUTOFF,
        "summary": summarise(cases),
        "cases": cases,
    }


def campaign(limit: int | None, start: int) -> dict:
    paths = sorted(glob.glob(str(ROOT / "tests" / "materials" / "*.cif")))
    paths += sorted(glob.glob(str(ROOT / "tests" / "external" / "core_mof" / "*.cif")))
    if limit is not None:
        paths = paths[:limit]
    cases: list[dict] = []
    for index, path in enumerate(paths):
        if index < start:
            continue
        cases.append(case(path))
        OUTPUT.write_text(json.dumps(document(cases), indent=1) + "\n")
    return document(cases)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--start", type=int, default=0)
    arguments = parser.parse_args()
    result = campaign(arguments.limit, arguments.start)
    if arguments.check:
        if json.loads(OUTPUT.read_text()) != result:
            print(f"stale {OUTPUT}")
            return 1
        print(f"ok {OUTPUT}")
        return 0
    OUTPUT.write_text(json.dumps(result, indent=1) + "\n")
    print(f"wrote {OUTPUT} ({result['summary']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
