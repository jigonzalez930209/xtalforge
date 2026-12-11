"""Tolerance ladders and diagnostics from spglib (Task 24.3.4).

For every corpus CIF and the default ladder the fixture records the detected
number and Hall number, the H-M symbol and the maximum distance of an atom to
its image under the spglib operation set. The last value is the reference for
``diagnose``.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = sorted((common.ROOT / "tests" / "corpus" / "simple").glob("*.cif"))
LADDER = [1e-5, 1e-4, 5e-4, 1e-3, 5e-3, 1e-2, 5e-2, 0.1, 0.2, 0.5]
TOLERANCES = {"symprec_A": 1e-5, "displacement_A": 1e-6}


def maximum_deviation(cell, symmetry) -> float:
    import numpy as np

    lattice, positions, numbers = cell
    metric = lattice @ lattice.T
    rotations = np.asarray(symmetry["rotations"], dtype=float)
    translations = np.asarray(symmetry["translations"], dtype=float)
    worst = 0.0
    for rotation, translation in zip(rotations, translations, strict=True):
        images = positions @ rotation.T + translation
        delta = images[:, None, :] - positions[None, :, :]
        delta -= np.round(delta)
        squared = np.einsum("ijk,kl,ijl->ij", delta, metric, delta)
        same = numbers[:, None] == numbers[None, :]
        distances = np.sqrt(np.maximum(squared, 0.0))
        nearest = np.where(same, distances, np.inf).min(axis=1)
        worst = max(worst, float(nearest.max()))
    return worst


def build() -> tuple[list[dict], list[Path]]:
    import ase.io
    import numpy as np
    import spglib

    cases = []
    inputs = []
    for path in FILES:
        atoms = ase.io.read(str(path))
        cell = (
            np.array(atoms.cell),
            atoms.get_scaled_positions(wrap=True),
            atoms.get_atomic_numbers(),
        )
        samples = []
        for symprec in LADDER:
            dataset = spglib.get_symmetry_dataset(cell, symprec=symprec)
            symmetry = spglib.get_symmetry(cell, symprec=symprec)
            if dataset is None or symmetry is None:
                samples.append(
                    {
                        "symprec": symprec,
                        "number": 0,
                        "hall_number": 0,
                        "international": "",
                        "max_displacement_A": 0.0,
                    }
                )
                continue
            samples.append(
                {
                    "symprec": symprec,
                    "number": int(dataset.number),
                    "hall_number": int(dataset.hall_number),
                    "international": str(dataset.international),
                    "max_displacement_A": maximum_deviation(cell, symmetry),
                }
            )
        inputs.append(path)
        cases.append(
            {
                "file": path.relative_to(common.ROOT).as_posix(),
                "samples": samples,
            }
        )
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/symmetry/tolerance.py",
        command="python scripts/reference/symmetry/tolerance.py",
        inputs=inputs,
        tool_versions=common.versions("spglib", "ase", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("symmetry", "tolerance", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
