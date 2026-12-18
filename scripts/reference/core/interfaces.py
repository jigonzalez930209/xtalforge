"""Zur-McGill lattice matches from pymatgen ZSLGenerator (Task 24.6.6)."""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

_REFERENCE_DIR = str(Path(__file__).resolve().parents[1])
sys.path.insert(0, _REFERENCE_DIR)
import common  # noqa: E402

# Keep scripts/reference/coverage.py from shadowing the coverage package used by numba.
sys.path.remove(_REFERENCE_DIR)

CASES = [
    {
        "name": "square-equal",
        "film": [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0]],
        "substrate": [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0]],
        "max_area": 36.0,
    },
    {
        "name": "square-strain",
        "film": [[4.0, 0.0, 0.0], [0.0, 4.0, 0.0]],
        "substrate": [[4.1, 0.0, 0.0], [0.0, 4.1, 0.0]],
        "max_area": 36.0,
    },
    {
        "name": "rect-strain",
        "film": [[3.0, 0.0, 0.0], [0.0, 5.0, 0.0]],
        "substrate": [[3.06, 0.0, 0.0], [0.0, 5.05, 0.0]],
        "max_area": 36.0,
    },
    {
        "name": "hex-hbn",
        "film": [[2.46, 0.0, 0.0], [-1.23, 2.13042249, 0.0]],
        "substrate": [[2.50, 0.0, 0.0], [-1.25, 2.16506351, 0.0]],
        "max_area": 25.0,
    },
    {
        "name": "tilted",
        "film": [[2.0, 0.0, 2.0], [0.0, 2.0, 2.0]],
        "substrate": [[2.0, 0.0, 2.0], [0.0, 2.0, 2.0]],
        "max_area": 25.0,
    },
]
TOLERANCES = {"relative": 1e-9}


def normal(a: list[float], b: list[float]) -> list[float]:
    cross = [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
    length = math.sqrt(sum(value * value for value in cross))
    return [value / length for value in cross]


def lattice(rows: list[list[float]]) -> list[list[float]]:
    c = [20.0 * value for value in normal(rows[0], rows[1])]
    return [rows[0], rows[1], c]


def matrix(values) -> list[list[int]]:
    return [[int(round(float(value))) for value in row] for row in values]


def case_for(case: dict) -> dict:
    import numpy as np
    from pymatgen.analysis.interfaces.zsl import ZSLGenerator, vec_angle

    film_vectors = np.array(case["film"])
    substrate_vectors = np.array(case["substrate"])
    generator = ZSLGenerator(max_area=case["max_area"])
    matches = []
    for match in generator(film_vectors, substrate_vectors):
        film = np.array(match.film_sl_vectors)
        substrate = np.array(match.substrate_sl_vectors)
        film_lengths = [float(np.linalg.norm(vector)) for vector in film]
        substrate_lengths = [float(np.linalg.norm(vector)) for vector in substrate]
        strains = [
            abs(substrate_lengths[index] / film_lengths[index] - 1.0)
            for index in range(2)
        ]
        film_angle = float(vec_angle(film[0], film[1]))
        substrate_angle = float(vec_angle(substrate[0], substrate[1]))
        matches.append(
            {
                "film_matrix": matrix(match.film_transformation),
                "substrate_matrix": matrix(match.substrate_transformation),
                "area": float(match.match_area),
                "strain": max(strains),
                "angle_mismatch": abs(math.degrees(film_angle - substrate_angle)),
                "film_lengths": film_lengths,
                "substrate_lengths": substrate_lengths,
            }
        )
    matches.sort(key=lambda item: (item["area"], item["film_matrix"], item["substrate_matrix"]))
    return {
        "name": case["name"],
        "film_lattice": lattice(case["film"]),
        "substrate_lattice": lattice(case["substrate"]),
        "max_area": case["max_area"],
        "options": {
            "max_index": 0,
            "max_area": case["max_area"],
            "area_ratio_tolerance": 0.09,
            "length_tolerance": 0.03,
            "angle_tolerance": 5.0,
            "angle_ratio_tolerance": 0.01,
        },
        "n_matches": len(matches),
        "matches": matches,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(case) for case in CASES]
    document = common.envelope(
        generator="scripts/reference/core/interfaces.py",
        command="python scripts/reference/core/interfaces.py",
        inputs=[],
        tool_versions=common.versions("pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "interfaces", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
