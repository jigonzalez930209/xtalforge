"""Standardized and primitive cells from spglib (Task 24.3.2).

For every catalogue material records the spglib conventional and primitive
standardized cells (idealized) and the detected space-group number.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MATERIALS = common.ROOT / "tests" / "materials" / "materials.json"
SYMPREC = 1e-3
TOLERANCES = {"lattice_relative": 1e-6, "position_A": 1e-6}


def standardize_case(path: Path, primitive: bool) -> dict:
    import ase.io
    import numpy as np
    import spglib

    atoms = ase.io.read(str(path))
    cell = (
        np.array(atoms.cell),
        atoms.get_scaled_positions(wrap=True),
        atoms.get_atomic_numbers(),
    )
    lattice, positions, numbers = spglib.standardize_cell(
        cell,
        to_primitive=primitive,
        no_idealize=False,
        symprec=SYMPREC,
    )
    dataset = spglib.get_symmetry_dataset(
        (lattice, positions, numbers), symprec=SYMPREC
    )
    return {
        "lattice": [[float(value) for value in row] for row in lattice],
        "positions": [[float(value) for value in row] for row in positions],
        "types": [int(value) for value in numbers],
        "volume": float(abs(np.linalg.det(lattice))),
        "number": int(dataset.number) if dataset is not None else 0,
    }


def build() -> tuple[list[dict], list[Path]]:
    import json

    materials = json.loads(MATERIALS.read_text())["materials"]
    cases = []
    inputs = []
    for material in materials:
        path = common.ROOT / material["file"]
        inputs.append(path)
        cases.append(
            {
                "slug": material["slug"],
                "file": material["file"],
                "conventional": standardize_case(path, False),
                "primitive": standardize_case(path, True),
            }
        )
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/symmetry/standardize.py",
        command="python scripts/reference/symmetry/standardize.py",
        inputs=inputs,
        tool_versions=common.versions("spglib", "ase", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("symmetry", "standardize", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
