"""Space-group dataset reference from spglib (Task 24.3.1).

For every corpus CIF records the full spglib dataset at symprec 1e-5, 1e-3,
1e-2 and 1e-1: number, Hall number, international symbol, choice, point group,
operation count, equivalent atoms, Wyckoff letters, site-symmetry symbols,
transformation matrix, origin shift and standardized cell.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = sorted((common.ROOT / "tests" / "corpus" / "simple").glob("*.cif"))
SYMPRECS = [1e-5, 1e-3, 1e-2, 1e-1]
TOLERANCES = {
    "matrix_absolute": 1e-5,
    "position_A": 1e-6,
    "std_position_A": 1e-5,
}


def case_for(path: Path, symprec: float) -> dict:
    import ase.io
    import numpy as np
    import spglib

    atoms = ase.io.read(str(path))
    cell = (
        np.array(atoms.cell),
        atoms.get_scaled_positions(wrap=True),
        atoms.get_atomic_numbers(),
    )
    dataset = spglib.get_symmetry_dataset(cell, symprec=symprec)
    if dataset is None:
        raise ValueError("spglib returned no dataset")
    equivalent_atoms = [int(value) for value in dataset.equivalent_atoms]
    mapping = sorted(set(equivalent_atoms))
    orbits = [mapping.index(value) for value in equivalent_atoms]
    symbols = atoms.get_chemical_symbols()
    scaled = atoms.get_scaled_positions(wrap=True)
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "symprec": symprec,
        "atoms": [
            {"element": symbol, "frac": [float(value) for value in frac]}
            for symbol, frac in zip(symbols, scaled)
        ],
        "number": int(dataset.number),
        "hall_number": int(dataset.hall_number),
        "international": str(dataset.international),
        "choice": str(dataset.choice),
        "pointgroup": str(dataset.pointgroup),
        "n_operations": len(dataset.rotations),
        "n_atoms": len(atoms),
        "orbits": orbits,
        "wyckoffs": [str(letter) for letter in dataset.wyckoffs],
        "site_symmetry_symbols": [str(symbol) for symbol in dataset.site_symmetry_symbols],
        "transformation_matrix": [[float(x) for x in row] for row in dataset.transformation_matrix],
        "origin_shift": [float(x) for x in dataset.origin_shift],
        "std_lattice": [[float(x) for x in row] for row in dataset.std_lattice],
        "std_positions": [[float(x) for x in row] for row in dataset.std_positions],
        "std_types": [int(x) for x in dataset.std_types],
    }


def build() -> tuple[list[dict], list[Path]]:
    cases = []
    inputs = []
    for path in FILES:
        try:
            for symprec in SYMPRECS:
                cases.append(case_for(path, symprec))
            inputs.append(path)
        except Exception as error:  # noqa: BLE001 - recorded per file
            print(f"skip {path.name}: {error}", file=sys.stderr)
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/symmetry/generate.py",
        command="python scripts/reference/symmetry/generate.py",
        inputs=inputs,
        tool_versions=common.versions("spglib", "ase", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("symmetry", "spglib_datasets", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
