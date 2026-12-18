"""DScribe descriptor campaign over the catalogue and the CoRE subset.

Streams every readable CIF through ``soap_descriptor``, ``acsf_descriptor``
and ``mbtr_descriptor`` and compares the result with DScribe. Only per-case
summary statistics are retained; conformers and reference matrices are
discarded after each structure.

MBTR is compared on a compact, non-periodic cluster because the Python
binding uses one cutoff for the distance grid and the angle triples. The
cluster preserves the structure's geometry and is embedded in a cell large
enough for the minimum-image distances to equal the direct ones.
"""

from __future__ import annotations

import argparse
import glob
import json
import math
import sys
from pathlib import Path

import numpy as np

REFERENCE = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REFERENCE))
import common  # noqa: E402
# ``scripts/reference/coverage.py`` shadows the coverage package used by
# numba, so keep the reference directory off the path after loading common.
sys.path.remove(str(REFERENCE))

ROOT = common.ROOT
CORPUS = ROOT / "tests" / "corpus"
CORE_MOF = ROOT / "tests" / "external" / "core_mof"
OUTPUT = ROOT / "tests" / "reference" / "materials" / "descriptors_dscribe.json"
SOAP_TOLERANCE = 5e-4
ACSF_TOLERANCE = 5e-6
MBTR_TOLERANCE = 5e-6
MAX_ATOMS = 1000
MAX_MBTR_ATOMS = 300
GRID = 32
TOLERANCES = {
    "soap": SOAP_TOLERANCE,
    "acsf": ACSF_TOLERANCE,
    "mbtr": MBTR_TOLERANCE,
}


def relative_error(actual: np.ndarray, reference: np.ndarray) -> float:
    scale = np.maximum(1.0, np.abs(reference))
    return float(np.max(np.abs(actual - reference) / scale))


def atomic_number(symbol: str) -> int:
    from ase.data import atomic_numbers

    return int(atomic_numbers[symbol])


def acsf_reorder(
    reference: np.ndarray,
    elements: list[str],
    g2: int,
    g3: int,
    g4: int,
) -> np.ndarray:
    """Maps DScribe's atomic-number blocks to the xtalforge element order."""

    order = sorted(elements, key=atomic_number)
    n = len(elements)
    block = 1 + g2 + g3
    columns: list[int] = []
    for element in elements:
        position = order.index(element)
        columns.extend(position * block + index for index in range(block))
    for high in range(n):
        for low in range(high + 1):
            first = order.index(elements[high])
            second = order.index(elements[low])
            low_index, high_index = min(first, second), max(first, second)
            ds_block = high_index * (high_index + 1) // 2 + low_index
            columns.extend(
                block * n + ds_block * g4 + index for index in range(g4)
            )
    return reference[:, columns]


def mbtr_reorder(
    reference: np.ndarray,
    elements: list[str],
    grid: int,
    angular: bool,
) -> np.ndarray:
    """Maps DScribe's atomic-number MBTR blocks to the xtalforge order."""

    order = sorted(elements, key=atomic_number)
    n = len(elements)
    columns: list[int] = []
    for first in range(n):
        for second in range(first, n):
            a = order.index(elements[first])
            b = order.index(elements[second])
            low, high = min(a, b), max(a, b)
            block = low * n - low * (low + 1) // 2 + high
            columns.extend(block * grid + index for index in range(grid))
    if angular:
        base = n * (n + 1) // 2 * grid
        for centre in range(n):
            for first in range(n):
                for second in range(first, n):
                    c = order.index(elements[centre])
                    a = order.index(elements[first])
                    b = order.index(elements[second])
                    low, high = min(a, b), max(a, b)
                    block = (
                        c * n * (n + 1) // 2
                        + high
                        + low * n
                        - low * (low + 1) // 2
                    )
                    columns.extend(base + block * grid + index for index in range(grid))
    return reference[columns]


def compact_cluster(document) -> tuple["object", float]:
    """Builds a non-periodic ASE cluster and its diameter."""

    from ase import Atoms

    p1 = document["p1"]
    lattice = np.array(document["lattice"]["matrix"])
    cart = np.array(p1["cart"])
    frac = np.array(p1["frac"])
    centre = cart.mean(axis=0)
    unwrapped = [
        min(
            (point + np.array(image) @ lattice for image in np.ndindex(3, 3, 3)),
            key=lambda candidate: float(np.linalg.norm(candidate - centre)),
        )
        for point in cart
    ]
    positions = np.array(unwrapped)
    positions -= positions.min(axis=0)
    positions += 5.0
    diameter = float(
        np.linalg.norm(positions[:, None, :] - positions[None, :, :], axis=2).max()
    )
    # The MBTR implementation always applies the minimum image. The box must
    # exceed twice the cluster diameter so that no fractional difference wraps.
    box = 2.0 * diameter + 20.0
    atoms = Atoms(
        symbols=p1["elements"],
        positions=positions,
        cell=np.eye(3) * box,
        pbc=False,
    )
    return atoms, diameter


def soap_error(text: str, document) -> tuple[str, float | None]:
    from ase import Atoms
    from dscribe.descriptors import SOAP

    import xtalforge

    p1 = document["p1"]
    atoms = Atoms(
        symbols=["C"] * p1["n_atoms"],
        positions=np.array(p1["cart"]),
        cell=np.array(document["lattice"]["matrix"]),
        pbc=True,
    )
    reference = SOAP(
        species=["C"],
        r_cut=4.0,
        n_max=2,
        l_max=1,
        sigma=0.5,
        periodic=True,
        average="off",
    ).create(atoms)
    actual = xtalforge.soap_descriptor(
        text, cutoff=4.0, n_max=2, l_max=1, sigma=0.5, average=False
    )
    return "ok", relative_error(np.array(actual["rows"]), reference)


def acsf_error(text: str, document) -> tuple[str, float | None]:
    from ase import Atoms
    from dscribe.descriptors import ACSF

    import xtalforge

    p1 = document["p1"]
    elements = sorted(set(p1["elements"]))
    if any(element in ("D", "T") for element in elements):
        return "skipped_isotope", None
    atoms = Atoms(
        symbols=p1["elements"],
        positions=np.array(p1["cart"]),
        cell=np.array(document["lattice"]["matrix"]),
        pbc=True,
    )
    g2 = [[0.05, 0.0], [0.3, 1.5]]
    g4 = [[0.005, 1.0, -1.0], [0.005, 4.0, 1.0]]
    reference = ACSF(
        r_cut=5.0,
        g2_params=g2,
        g4_params=g4,
        species=elements,
        periodic=True,
    ).create(atoms)
    actual = xtalforge.acsf_descriptor(text, cutoff=5.0, average=False)
    reference = acsf_reorder(reference, actual["elements"], 2, 0, 2)
    return "ok", relative_error(np.array(actual["rows"]), reference)


def mbtr_error(text: str, document) -> tuple[str, float | None]:
    from ase.io import write
    from dscribe.descriptors import MBTR

    import xtalforge

    elements = sorted(set(document["p1"]["elements"]))
    if any(element in ("D", "T") for element in elements):
        return "skipped_isotope", None
    atoms, diameter = compact_cluster(document)
    if len(atoms) > MAX_MBTR_ATOMS:
        return "skipped_large", None
    import tempfile

    handle, name = tempfile.mkstemp(suffix=".cif")
    Path(name).unlink(missing_ok=True)
    try:
        write(name, atoms)
        cutoff = diameter + 0.01
        actual = xtalforge.mbtr_descriptor(
            Path(name).read_text(),
            cutoff=cutoff,
            grid=GRID,
            sigma=0.1,
            angular=True,
        )
    finally:
        Path(name).unlink(missing_ok=True)
    distance = MBTR(
        species=elements,
        periodic=False,
        geometry={"function": "distance"},
        grid={"min": 0.0, "max": cutoff, "n": GRID, "sigma": 0.1},
    ).create(atoms)
    angle = MBTR(
        species=elements,
        periodic=False,
        geometry={"function": "angle"},
        grid={"min": 0.0, "max": 180.0, "n": GRID, "sigma": 0.1},
    ).create(atoms)
    reference = mbtr_reorder(
        np.concatenate([distance, angle]), actual["elements"], GRID, True
    )
    return "ok", relative_error(np.array(actual["features"]), reference)


def case(path: str) -> dict:
    try:
        label = str(Path(path).resolve().relative_to(ROOT))
    except ValueError:
        label = path
    entry: dict = {
        "path": label,
        "atoms": 0,
        "status": "ok",
        "soap": None,
        "acsf": None,
        "mbtr": None,
        "soap_passed": False,
        "acsf_passed": False,
        "mbtr_passed": False,
    }
    try:
        import xtalforge

        text = Path(path).read_text()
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
    for name, function, tolerance in (
        ("soap", soap_error, SOAP_TOLERANCE),
        ("acsf", acsf_error, ACSF_TOLERANCE),
        ("mbtr", mbtr_error, MBTR_TOLERANCE),
    ):
        try:
            status, error = function(text, document)
        except Exception as failure:  # noqa: BLE001 - the campaign records the failure
            entry[name] = None
            entry[f"{name}_status"] = f"failed: {str(failure)[:80]}"
            continue
        entry[f"{name}_status"] = status
        if error is None:
            continue
        entry[name] = error
        entry[f"{name}_passed"] = error <= tolerance
    return entry


def summarise(cases: list[dict]) -> dict:
    summary = {
        "total": len(cases),
        "read_failed": sum(case["status"] == "read_failed" for case in cases),
        "skipped_large": sum(case["status"] == "skipped_large" for case in cases),
        "skipped_disorder": sum(
            case["status"] == "skipped_disorder" for case in cases
        ),
    }
    for name in ("soap", "acsf", "mbtr"):
        measured = [
            case[name]
            for case in cases
            if case.get(f"{name}_status") == "ok" and case[name] is not None
        ]
        summary[f"{name}_measured"] = len(measured)
        summary[f"{name}_passed"] = sum(
            case.get(f"{name}_passed", False) for case in cases
        )
        summary[f"{name}_worst"] = max(measured, default=0.0)
    return summary


def document(cases: list[dict]) -> dict:
    return {
        "schema_version": 1,
        "generator": "scripts/reference/materials/descriptors_dscribe.py",
        "source": "tests/corpus and tests/external/core_mof",
        "tool_versions": common.versions("dscribe", "ase", "xtalforge"),
        "tolerances": TOLERANCES,
        "options": {
            "soap": {"cutoff": 4.0, "n_max": 2, "l_max": 1, "sigma": 0.5},
            "acsf": {
                "cutoff": 5.0,
                "g2": [[0.05, 0.0], [0.3, 1.5]],
                "g4": [[0.005, 1.0, -1.0], [0.005, 4.0, 1.0]],
            },
            "mbtr": {"grid": GRID, "sigma": 0.1, "cluster": True},
        },
        "summary": summarise(cases),
        "cases": cases,
    }


def campaign(limit: int | None, start: int) -> dict:
    paths = sorted(glob.glob(str(CORPUS / "**" / "*.cif"), recursive=True))
    paths += sorted(glob.glob(str(CORE_MOF / "*.cif")))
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
