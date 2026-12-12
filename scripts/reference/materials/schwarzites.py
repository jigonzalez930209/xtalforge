"""Recorded RDF and coordination goldens for the schwarzite builders
(Task 24.11.3).

The Crystal-Builder distributions are not available in this environment, so
this fixture records the deterministic distributions of the current builders;
the external comparison is tracked as Task 24.11.9.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CUTOFF = 1.82
BINS = 120
R_MAX = 6.0
TOLERANCES = {
    "rdf_absolute": 1e-6,
    "coordination_exact": 0.0,
    "mean_bond_angstrom": 1e-9,
}


def case(name: str, structure: dict) -> dict:
    lattice = np.array(structure["lattice"]["matrix"])
    frac = np.array([site["frac"] for site in structure["sites"]])
    count = len(frac)
    volume = abs(float(np.linalg.det(lattice)))
    density = count / volume
    degree = np.zeros(count, dtype=int)
    values = []
    for first in range(count):
        for second in range(first + 1, count):
            delta = frac[second] - frac[first]
            delta -= np.round(delta)
            distance = float(np.linalg.norm(delta @ lattice))
            values.append(distance)
            if distance < CUTOFF:
                degree[first] += 1
                degree[second] += 1
    values = np.array(values)
    bond = values[values < CUTOFF]
    dr = R_MAX / BINS
    histogram = np.zeros(BINS)
    for distance in values:
        if 0.0 < distance < R_MAX:
            histogram[int(distance / dr)] += 2.0
    radius = (np.arange(BINS) + 0.5) * dr
    shell = 4.0 * np.pi * radius * radius * dr * density * count
    return {
        "name": name,
        "atoms": count,
        "volume": volume,
        "coordination": np.bincount(degree, minlength=5).tolist(),
        "mean_bond": float(bond.mean()),
        "rdf": {
            "min": 0.0,
            "max": R_MAX,
            "bins": BINS,
            "values": (histogram / shell).tolist(),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    import xtalforge

    cases = [
        case("ztc", xtalforge.build_ztc()),
        case("schwarzite", xtalforge.build_schwarzite()),
    ]
    document = common.envelope(
        generator="scripts/reference/materials/schwarzites.py",
        command="python scripts/reference/materials/schwarzites.py",
        inputs=[],
        tool_versions=common.versions("xtalforge"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "schwarzites", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
