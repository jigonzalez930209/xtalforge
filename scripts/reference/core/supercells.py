"""Supercell reference from pymatgen (Task 24.2.5).

Diagonal and non-diagonal integer matrices on four materials: the cell
matrix, atom count, volume and fractional positions after
`Structure.make_supercell`.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MATERIALS = ["Si.cif", "NaCl.cif", "TiO2.cif", "quartz.cif"]
MATRICES = [
    [[2, 0, 0], [0, 1, 0], [0, 0, 1]],
    [[1, 0, 0], [0, 2, 0], [0, 0, 3]],
    [[1, 1, 0], [0, 1, 0], [0, 0, 1]],
    [[2, 1, 0], [0, 1, 0], [0, 0, 1]],
]
TOLERANCES = {"lattice_relative": 1e-9, "position_A": 1e-9}


def case_for(name: str, matrix) -> dict:
    from pymatgen.core import Structure
    from pymatgen.transformations.standard_transformations import SupercellTransformation

    path = common.ROOT / "tests" / "corpus" / "simple" / name
    structure = Structure.from_file(str(path))
    supercell = SupercellTransformation(matrix).apply_transformation(structure)
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "matrix": matrix,
        "cell": [[float(value) for value in row] for row in supercell.lattice.matrix],
        "volume": float(supercell.volume),
        "n_atoms": len(supercell),
        "atoms": [
            {
                "element": site.specie.symbol,
                "frac": [float(value) for value in site.frac_coords],
            }
            for site in supercell
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(name, matrix) for name in MATERIALS for matrix in MATRICES]
    inputs = [common.ROOT / "tests" / "corpus" / "simple" / name for name in MATERIALS]
    document = common.envelope(
        generator="scripts/reference/core/supercells.py",
        command="python scripts/reference/core/supercells.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "supercells", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
