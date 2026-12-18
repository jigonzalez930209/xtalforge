"""Optimal cube-like supercells against ASE (Task 24.2.5).

ASE's `find_optimal_cell_shape` is the independent implementation of the
length-deviation objective. The fixture records the transformation matrix and
the achieved score for representative crystal systems; the Rust test compares
the score and the determinant, not the orientation of a tied matrix.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CASES = [
    ("tests/corpus/simple/Si.cif", [2, 3, 8, 12]),
    ("tests/corpus/simple/NaCl.cif", [2, 4, 9]),
    ("tests/corpus/simple/TiO2.cif", [2, 6, 12]),
    ("tests/corpus/simple/quartz.cif", [3, 8, 12]),
    ("tests/corpus/simple/graphite.cif", [4, 9, 16]),
    ("tests/materials/gypsum.cif", [2, 5, 12]),
]


def build() -> tuple[list[dict], list[Path]]:
    import numpy as np
    from ase.build.supercells import eval_length_deviation, find_optimal_cell_shape
    from ase.io import read

    cases = []
    inputs = []
    for relative, sizes in CASES:
        path = common.ROOT / relative
        atoms = read(str(path))
        cell = np.array(atoms.cell)
        inputs.append(path)
        for cells in sizes:
            matrix = find_optimal_cell_shape(cell, cells, "sc")
            score = float(eval_length_deviation(matrix @ cell, "sc"))
            cases.append(
                {
                    "file": relative,
                    "cells": cells,
                    "matrix": [[int(value) for value in row] for row in matrix],
                    "score": score,
                }
            )
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/core/optimal_supercells.py",
        command="python scripts/reference/core/optimal_supercells.py",
        inputs=inputs,
        tool_versions=common.versions("ase", "numpy"),
        tolerances={"score_absolute": 1e-9, "determinant_exact": 0.0},
        cases=cases,
    )
    return common.finish("core", "optimal_supercells", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
