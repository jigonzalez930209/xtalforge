"""Coordination campaign against pymatgen (Task 24.4.4).

Compares ``crystalnn_exact``, ``cutoff`` (with the pymatgen minimum-distance
radius) and ``voronoi_exact`` with pymatgen's ``CrystalNN``,
``MinimumDistanceNN`` and ``VoronoiNN`` on the materials catalogue and the
CoRE subset.
"""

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
MINIMUM_DISTANCE_TOLERANCE = 0.1


def has_duplicate_sites(p1: dict) -> bool:
    """True when two P1 sites coincide, which makes the Voronoi cell degenerate."""
    cart = p1["cart"]
    for first in range(len(cart)):
        for second in range(first + 1, len(cart)):
            squared = sum(
                (cart[first][axis] - cart[second][axis]) ** 2 for axis in range(3)
            )
            if squared < 0.01:
                return True
    return False


def crystal_nn(
    text: str,
    structure: object,
    index: int,
) -> tuple[int, list[tuple[int, tuple[int, ...]]], list[float], float]:
    import xtalforge
    from pymatgen.analysis.local_env import CrystalNN

    data = CrystalNN().get_nn_data(structure, index)
    best = max(data.cn_weights, key=lambda key: data.cn_weights[key])
    entries = data.cn_nninfo[best]
    expected_set = sorted(
        (int(entry["site_index"]), tuple(int(value) for value in entry["image"]))
        for entry in entries
    )
    expected_weights = sorted(round(float(entry["weight"]), 3) for entry in entries)
    ours = xtalforge.coordination(
        text, index, strategy="crystalnn_exact", cutoff=CUTOFF
    )
    actual_set = sorted(
        (int(neighbor["index"]), tuple(int(value) for value in neighbor["image"]))
        for neighbor in ours["neighbors"]
    )
    actual_weights = sorted(round(float(neighbor["weight"]), 3) for neighbor in ours["neighbors"])
    delta = 0.0
    if expected_set == actual_set:
        delta = max(
            (
                abs(expected - actual)
                for expected, actual in zip(expected_weights, actual_weights)
            ),
            default=0.0,
        )
    return int(best), expected_set, actual_set, delta


def minimum_distance(text: str, structure: object, index: int) -> tuple[int, int]:
    import xtalforge
    from pymatgen.analysis.local_env import MinimumDistanceNN

    info = MinimumDistanceNN().get_nn_info(structure, index)
    reference = len(info)
    if not info:
        return reference, -1
    distance = min(float(entry["site"].nn_distance) for entry in info)
    ours = xtalforge.coordination(
        text,
        index,
        strategy="cutoff",
        cutoff=distance * (1.0 + MINIMUM_DISTANCE_TOLERANCE) + 1e-9,
    )
    return reference, int(ours["number"])


def voronoi(text: str, structure: object, index: int) -> tuple[
    list[tuple[int, tuple[int, ...]]], list[tuple[int, tuple[int, ...]]]
]:
    import xtalforge
    from pymatgen.analysis.local_env import VoronoiNN

    reference = VoronoiNN(
        weight="solid_angle", targets=structure.elements, cutoff=CUTOFF
    ).get_nn_info(structure, index)
    expected = sorted(
        (int(entry["site_index"]), tuple(int(value) for value in entry["image"]))
        for entry in reference
    )
    ours = xtalforge.coordination(
        text, index, strategy="voronoi_exact", cutoff=CUTOFF, solid_angle=0.0
    )
    actual = sorted(
        (int(neighbor["index"]), tuple(int(value) for value in neighbor["image"]))
        for neighbor in ours["neighbors"]
    )
    return expected, actual


def case(path: str) -> dict:
    import warnings

    import xtalforge
    from pymatgen.core import Structure

    warnings.filterwarnings("ignore")
    label = str(Path(path).resolve().relative_to(ROOT))
    entry: dict = {
        "path": label,
        "atoms": 0,
        "status": "ok",
        "crystalnn_mismatches": [],
        "weight_mismatches": [],
        "minimum_distance_mismatches": [],
        "voronoi_mismatches": [],
        "max_weight_delta": 0.0,
        "expected": None,
        "actual": None,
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
    if has_duplicate_sites(p1):
        entry["status"] = "skipped_degenerate"
        return entry
    try:
        structure = Structure(
            lattice=document["lattice"]["matrix"],
            species=p1["elements"],
            coords=p1["frac"],
            coords_are_cartesian=False,
        )
        expected_cn: list[int] = []
        actual_cn: list[int] = []
        for index in range(p1["n_atoms"]):
            reference_cn, expected_set, actual_set, delta = crystal_nn(text, structure, index)
            expected_cn.append(reference_cn)
            actual_cn.append(len(actual_set))
            if expected_cn[-1] != actual_cn[-1] or expected_set != actual_set:
                entry["crystalnn_mismatches"].append(index)
            elif delta > 0.0:
                entry["weight_mismatches"].append(index)
                entry["max_weight_delta"] = round(max(entry["max_weight_delta"], delta), 6)
            reference_cn, actual_cn_value = minimum_distance(text, structure, index)
            if reference_cn != actual_cn_value:
                entry["minimum_distance_mismatches"].append(index)
            expected_faces, actual_faces = voronoi(text, structure, index)
            if expected_faces != actual_faces:
                entry["voronoi_mismatches"].append(index)
        entry["expected"] = expected_cn
        entry["actual"] = actual_cn
    except Exception as error:  # noqa: BLE001 - the campaign records the failure
        entry["status"] = "failed"
        entry["error"] = str(error)[:120]
        return entry
    if (
        entry["crystalnn_mismatches"]
        or entry["minimum_distance_mismatches"]
        or entry["voronoi_mismatches"]
    ):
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
        "skipped_degenerate": sum(
            case["status"] == "skipped_degenerate" for case in cases
        ),
        "crystalnn_sites": sum(len(case["crystalnn_mismatches"]) for case in cases),
        "weight_sites": sum(len(case["weight_mismatches"]) for case in cases),
        "minimum_distance_sites": sum(
            len(case["minimum_distance_mismatches"]) for case in cases
        ),
        "voronoi_sites": sum(len(case["voronoi_mismatches"]) for case in cases),
        "max_weight_delta": round(
            max((case["max_weight_delta"] for case in cases), default=0.0), 6
        ),
    }


def document(cases: list[dict]) -> dict:
    return {
        "schema_version": 1,
        "generator": "scripts/reference/materials/crystal_nn_exact.py",
        "source": "tests/materials and tests/external/core_mof",
        "tool_versions": common.versions("pymatgen", "xtalforge"),
        "cutoff": CUTOFF,
        "minimum_distance_tolerance": MINIMUM_DISTANCE_TOLERANCE,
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
