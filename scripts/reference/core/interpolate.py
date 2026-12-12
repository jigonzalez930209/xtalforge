"""Linear interpolation reference from pymatgen (Task 24.4.6)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from pymatgen.core import Lattice, Structure

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {"fractional_absolute": 1e-12}
IMAGES = 3
LATTICE = Lattice([[5.0, 0.0, 0.0], [1.0, 5.3, 0.0], [0.5, 0.8, 5.8]])


def case(name: str, start: list[list[float]], end: list[list[float]]) -> dict:
    first = Structure(LATTICE, ["C", "N"], start)
    second = Structure(LATTICE, ["C", "N"], end)
    frames = first.interpolate(
        second,
        nimages=IMAGES + 1,
        interpolate_lattices=False,
        pbc=True,
    )
    return {
        "name": name,
        "lattice": [[float(value) for value in row] for row in LATTICE.matrix],
        "parameters": [float(value) for value in LATTICE.parameters],
        "elements": ["C", "N"],
        "start": start,
        "end": end,
        "images": IMAGES,
        "frames": [
            [[float(value) for value in frac] for frac in frame.frac_coords]
            for frame in frames[1:-1]
        ],
    }


def build() -> tuple[dict, list[Path]]:
    cases = [
        case(
            "linear",
            [[0.1, 0.2, 0.3], [0.4, 0.5, 0.6]],
            [[0.2, 0.3, 0.4], [0.5, 0.6, 0.7]],
        ),
        case(
            "periodic",
            [[0.95, 0.2, 0.3], [0.4, 0.5, 0.6]],
            [[0.05, 0.3, 0.4], [0.5, 0.6, 0.7]],
        ),
    ]
    return cases, []


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/core/interpolate.py",
        command="python scripts/reference/core/interpolate.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "interpolate", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
