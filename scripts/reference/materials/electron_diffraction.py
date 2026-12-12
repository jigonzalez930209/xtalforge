"""Electron diffraction spot patterns from pymatgen (Task 24.10.2)."""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

VOLTAGE_KV = 200.0
CAMERA_LENGTH_CM = 50.0
FIELD_OF_VIEW_MM = 40.0
TOLERANCES = {"reciprocal_angstrom": 1e-4, "intensity_relative": 5e-2}

STRUCTURES = [
    (
        "copper-001",
        [[3.615, 0.0, 0.0], [0.0, 3.615, 0.0], [0.0, 0.0, 3.615]],
        ["Cu"] * 4,
        [[0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]],
        [0, 0, 1],
    ),
    (
        "copper-011",
        [[3.615, 0.0, 0.0], [0.0, 3.615, 0.0], [0.0, 0.0, 3.615]],
        ["Cu"] * 4,
        [[0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]],
        [0, 1, 1],
    ),
    (
        "silicon-001",
        [[5.431, 0.0, 0.0], [0.0, 5.431, 0.0], [0.0, 0.0, 5.431]],
        ["Si"] * 8,
        [
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
            [0.25, 0.25, 0.25],
            [0.25, 0.75, 0.75],
            [0.75, 0.25, 0.75],
            [0.75, 0.75, 0.25],
        ],
        [0, 0, 1],
    ),
    (
        "silicon-110",
        [[5.431, 0.0, 0.0], [0.0, 5.431, 0.0], [0.0, 0.0, 5.431]],
        ["Si"] * 8,
        [
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
            [0.25, 0.25, 0.25],
            [0.25, 0.75, 0.75],
            [0.75, 0.25, 0.75],
            [0.75, 0.75, 0.25],
        ],
        [1, 1, 0],
    ),
    (
        "nacl-001",
        [[5.64, 0.0, 0.0], [0.0, 5.64, 0.0], [0.0, 0.0, 5.64]],
        ["Na"] * 4 + ["Cl"] * 4,
        [
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
            [0.5, 0.0, 0.0],
            [0.0, 0.5, 0.0],
            [0.0, 0.0, 0.5],
            [0.5, 0.5, 0.5],
        ],
        [0, 0, 1],
    ),
]


def case(name, lattice, elements, positions, zone_axis) -> dict:
    from pymatgen.analysis.diffraction.tem import TEMCalculator
    from pymatgen.core import Lattice, Structure

    structure = Structure(Lattice(lattice), elements, positions)
    calculator = TEMCalculator(
        beam_direction=tuple(zone_axis),
        camera_length=CAMERA_LENGTH_CM,
        voltage=VOLTAGE_KV,
    )
    pattern = calculator.get_pattern(structure)
    spots = []
    for _, row in pattern.iterrows():
        x_cm, y_cm = row["Position"]
        x_mm = float(x_cm) * 10.0
        y_mm = float(y_cm) * 10.0
        if math.hypot(x_mm, y_mm) > FIELD_OF_VIEW_MM / 2.0:
            continue
        intensity = float(row["Intensity (norm)"])
        if intensity < 1e-6:
            continue
        spots.append(
            {
                "hkl": [int(value) for value in row["(hkl)"]],
                "x_mm": x_mm,
                "y_mm": y_mm,
                "intensity": intensity,
                "d": float(row["Interplanar Spacing"]),
            }
        )
    return {
        "name": name,
        "lattice": lattice,
        "elements": elements,
        "positions": positions,
        "zone_axis": zone_axis,
        "voltage_kv": VOLTAGE_KV,
        "camera_length_cm": CAMERA_LENGTH_CM,
        "field_of_view_mm": FIELD_OF_VIEW_MM,
        "spots": spots,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/electron_diffraction.py",
        command="python scripts/reference/materials/electron_diffraction.py",
        inputs=[],
        tool_versions=common.versions("pymatgen"),
        tolerances=TOLERANCES,
        cases=[case(*item) for item in STRUCTURES],
    )
    return common.finish(
        "materials", "electron_diffraction", document, check=arguments.check
    )


if __name__ == "__main__":
    raise SystemExit(main())
