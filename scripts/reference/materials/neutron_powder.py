"""Neutron powder patterns from pymatgen (Task 24.10.1)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

WAVELENGTH = 1.5406
TWO_THETA_RANGE = [5.0, 120.0]
TOLERANCES = {"two_theta_degree": 1e-4, "intensity_relative": 1e-3}

STRUCTURES = [
    (
        "nacl",
        [[5.64, 0.0, 0.0], [0.0, 5.64, 0.0], [0.0, 0.0, 5.64]],
        ["Na", "Na", "Na", "Na", "Cl", "Cl", "Cl", "Cl"],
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
    ),
    (
        "silicon",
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
    ),
    (
        "caf2",
        [[5.463, 0.0, 0.0], [0.0, 5.463, 0.0], [0.0, 0.0, 5.463]],
        ["Ca"] * 4 + ["F"] * 8,
        [
            [0.0, 0.0, 0.0],
            [0.0, 0.5, 0.5],
            [0.5, 0.0, 0.5],
            [0.5, 0.5, 0.0],
            [0.25, 0.25, 0.25],
            [0.25, 0.25, 0.75],
            [0.25, 0.75, 0.25],
            [0.25, 0.75, 0.75],
            [0.75, 0.25, 0.25],
            [0.75, 0.25, 0.75],
            [0.75, 0.75, 0.25],
            [0.75, 0.75, 0.75],
        ],
    ),
    (
        "lih",
        [[4.08, 0.0, 0.0], [0.0, 4.08, 0.0], [0.0, 0.0, 4.08]],
        ["Li"] * 4 + ["H"] * 4,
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
    ),
]


def case(name: str, lattice, elements, positions) -> dict:
    from pymatgen.analysis.diffraction.neutron import NDCalculator
    from pymatgen.core import Lattice, Structure

    structure = Structure(Lattice(lattice), elements, positions)
    pattern = NDCalculator(wavelength=WAVELENGTH).get_pattern(
        structure, scaled=True, two_theta_range=TWO_THETA_RANGE
    )
    peaks = []
    for index, two_theta in enumerate(pattern.x):
        families = pattern.hkls[index]
        peaks.append(
            {
                "two_theta": float(two_theta),
                "intensity": float(pattern.y[index]),
                "d": float(pattern.d_hkls[index]),
                "multiplicity": int(families[0]["multiplicity"]),
                "hkl": list(families[0]["hkl"]),
            }
        )
    return {
        "name": name,
        "lattice": lattice,
        "elements": elements,
        "positions": positions,
        "wavelength": WAVELENGTH,
        "two_theta_range": TWO_THETA_RANGE,
        "peaks": peaks,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/neutron_powder.py",
        command="python scripts/reference/materials/neutron_powder.py",
        inputs=[],
        tool_versions=common.versions("pymatgen"),
        tolerances=TOLERANCES,
        cases=[case(*item) for item in STRUCTURES],
    )
    return common.finish("materials", "neutron_powder", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
