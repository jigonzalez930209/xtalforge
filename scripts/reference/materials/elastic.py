"""Derived elastic moduli from pymatgen (Task 24.7.3)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {"relative": 1e-9}


def cubic(c11, c12, c44):
    matrix = [[0.0] * 6 for _ in range(6)]
    for index in range(3):
        matrix[index][index] = c11
    for first in range(3):
        for second in range(3):
            if first != second:
                matrix[first][second] = c12
    for index in range(3, 6):
        matrix[index][index] = c44
    return matrix


def hexagonal(c11, c12, c13, c33, c44):
    matrix = [[0.0] * 6 for _ in range(6)]
    matrix[0][0] = c11
    matrix[1][1] = c11
    matrix[2][2] = c33
    matrix[0][1] = c12
    matrix[1][0] = c12
    matrix[0][2] = c13
    matrix[2][0] = c13
    matrix[1][2] = c13
    matrix[2][1] = c13
    for index in range(3, 6):
        matrix[index][index] = c44
    return matrix


def triclinic():
    matrix = [
        [200.0, 20.0, 15.0, 5.0, 4.0, 3.0],
        [20.0, 150.0, 18.0, 6.0, 5.0, 4.0],
        [15.0, 18.0, 120.0, 7.0, 6.0, 5.0],
        [5.0, 6.0, 7.0, 80.0, 8.0, 6.0],
        [4.0, 5.0, 6.0, 8.0, 60.0, 7.0],
        [3.0, 4.0, 5.0, 6.0, 7.0, 40.0],
    ]
    return matrix


def main() -> int:
    from pymatgen.analysis.elasticity import ElasticTensor

    cases = [
        ("cubic-silicon", cubic(165.7, 63.9, 79.6)),
        ("hexagonal", hexagonal(497.0, 163.0, 116.0, 556.0, 148.0)),
        ("triclinic", triclinic()),
    ]
    output = []
    for name, matrix in cases:
        tensor = ElasticTensor.from_voigt(matrix)
        output.append(
            {
                "name": name,
                "stiffness": matrix,
                "bulk_voigt": float(tensor.k_voigt),
                "bulk_reuss": float(tensor.k_reuss),
                "bulk_hill": float(tensor.k_vrh),
                "shear_voigt": float(tensor.g_voigt),
                "shear_reuss": float(tensor.g_reuss),
                "shear_hill": float(tensor.g_vrh),
                "young_gpa": float(tensor.y_mod) / 1e9,
                "poisson": float(tensor.homogeneous_poisson),
            }
        )
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/elastic.py",
        command="python scripts/reference/materials/elastic.py",
        inputs=[],
        tool_versions=common.versions("pymatgen"),
        tolerances=TOLERANCES,
        cases=output,
    )
    return common.finish("materials", "elastic", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
