"""Wulff shapes from pymatgen (Task 24.6.2)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {"relative": 1e-6}


def expand(hkl: tuple[int, int, int], energy: float) -> list[tuple[tuple[int, int, int], float]]:
    h, k, l = hkl
    directions = {
        (h, k, l),
        (-h, -k, -l),
        (h, l, k),
        (-h, -l, -k),
        (k, h, l),
        (-k, -h, -l),
        (k, l, h),
        (-k, -l, -h),
        (l, h, k),
        (-l, -h, -k),
        (l, k, h),
        (-l, -k, -h),
    }
    return [(direction, energy) for direction in sorted(directions)]


def case(name: str, matrix, energies) -> dict:
    from pymatgen.analysis.wulff import WulffShape
    from pymatgen.core import Lattice

    expanded = []
    for hkl, energy in energies:
        expanded.extend(expand(hkl, energy))
    shape = WulffShape(
        Lattice(matrix),
        [hkl for hkl, _ in energies],
        [energy for _, energy in energies],
    )
    fractions = {
        " ".join(str(value) for value in hkl): float(fraction)
        for hkl, fraction in shape.area_fraction_dict.items()
    }
    energy_fractions = {}
    for hkl, fraction in shape.area_fraction_dict.items():
        energy = float(shape.miller_energy_dict[hkl])
        energy_fractions[energy] = energy_fractions.get(energy, 0.0) + float(fraction)
    return {
        "name": name,
        "lattice": matrix,
        "energies": [{"hkl": list(hkl), "energy": energy} for hkl, energy in expanded],
        "volume": float(shape.volume),
        "surface_area": float(shape.surface_area),
        "shape_factor": float(shape.shape_factor),
        "anisotropy": float(shape.anisotropy),
        "area_fractions": fractions,
        "energy_fractions": [
            {"energy": energy, "fraction": fraction}
            for energy, fraction in sorted(energy_fractions.items())
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cubic = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]]
    tetragonal = [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0], [0.0, 0.0, 6.0]]
    cases = [
        case("cube", cubic, [((1, 0, 0), 1.0)]),
        {
            "name": "tetragonal",
            "lattice": tetragonal,
            "energies": [
                *[
                    ({"hkl": [h, k, l], "energy": energy})
                    for h, k, l, energy in (
                        (1, 0, 0, 1.0), (-1, 0, 0, 1.0),
                        (0, 1, 0, 1.0), (0, -1, 0, 1.0),
                        (0, 0, 1, 1.2), (0, 0, -1, 1.2),
                        (1, 1, 0, 1.1), (-1, -1, 0, 1.1),
                        (1, -1, 0, 1.1), (-1, 1, 0, 1.1),
                    )
                ]
            ],
        },
    ]
    from pymatgen.analysis.wulff import WulffShape
    from pymatgen.core import Lattice

    for entry in cases:
        if entry.get("volume") is not None:
            continue
        shape = WulffShape(
            Lattice(entry["lattice"]),
            [tuple(item["hkl"]) for item in entry["energies"]],
            [item["energy"] for item in entry["energies"]],
        )
        entry["volume"] = float(shape.volume)
        entry["surface_area"] = float(shape.surface_area)
        entry["shape_factor"] = float(shape.shape_factor)
        entry["anisotropy"] = float(shape.anisotropy)
        entry["area_fractions"] = {
            " ".join(str(value) for value in hkl): float(fraction)
            for hkl, fraction in shape.area_fraction_dict.items()
        }
        energy_fractions = {}
        for hkl, fraction in shape.area_fraction_dict.items():
            energy = float(shape.miller_energy_dict[hkl])
            energy_fractions[energy] = energy_fractions.get(energy, 0.0) + float(fraction)
        entry["energy_fractions"] = [
            {"energy": energy, "fraction": fraction}
            for energy, fraction in sorted(energy_fractions.items())
        ]

    document = common.envelope(
        generator="scripts/reference/materials/wulff.py",
        command="python scripts/reference/materials/wulff.py",
        inputs=[],
        tool_versions=common.versions("pymatgen"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "wulff", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
