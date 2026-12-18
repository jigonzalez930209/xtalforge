"""Wyckoff letters and ITA multiplicities from spglib and cctbx (Task 24.3.3).

spglib supplies the letter and site symmetry on the raw catalogue cell;
cctbx supplies the ITA conventional multiplicity for that letter.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MATERIALS = common.ROOT / "tests" / "materials" / "materials.json"
SYMPREC = 1e-3
TOLERANCES = {"letter_exact": 0.5, "multiplicity_exact": 0.5}


def cctbx_multiplicities(number: int, tables: dict[int, dict[str, int]]) -> dict[str, int]:
    return tables.get(number, {})


def build() -> tuple[list[dict], list[Path]]:
    import ase.io
    import json
    import numpy as np
    import spglib

    tables = {
        int(case["number"]): {
            str(letter): int(multiplicity)
            for letter, multiplicity in case["multiplicities"].items()
        }
        for case in json.loads(
            (common.ROOT / "tests/reference/symmetry/cctbx_multiplicities.json").read_text()
        )["cases"]
    }
    cases = []
    inputs = []
    for material in json.loads(MATERIALS.read_text())["materials"]:
        path = common.ROOT / material["file"]
        atoms = ase.io.read(str(path))
        cell = (
            np.array(atoms.cell),
            atoms.get_scaled_positions(wrap=True),
            atoms.get_atomic_numbers(),
        )
        dataset = spglib.get_symmetry_dataset(cell, symprec=SYMPREC)
        if dataset is None:
            continue
        multiplicities = cctbx_multiplicities(int(dataset.number), tables)
        inputs.append(path)
        cases.append(
            {
                "slug": material["slug"],
                "file": material["file"],
                "number": int(dataset.number),
                "atoms": [
                    {
                        "element": str(atoms.get_chemical_symbols()[index]),
                        "letter": str(letter),
                        "multiplicity": int(multiplicities.get(str(letter), 0)),
                        "site_symmetry": str(dataset.site_symmetry_symbols[index]),
                    }
                    for index, letter in enumerate(dataset.wyckoffs)
                ],
            }
        )
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/symmetry/wyckoff.py",
        command="python scripts/reference/symmetry/wyckoff.py",
        inputs=inputs,
        tool_versions=common.versions("spglib", "cctbx-base", "ase", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("symmetry", "wyckoff", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
