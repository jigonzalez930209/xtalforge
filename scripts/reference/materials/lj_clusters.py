"""Lennard-Jones cluster minima from ASE (Task 24.7.4/24.7.11)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {"energy_absolute": 1e-5, "distance_absolute": 1e-5}


def fcc_fragment(count: int, spacing: float) -> list[list[float]]:
    points = []
    for i in range(-2, 3):
        for j in range(-2, 3):
            for k in range(-2, 3):
                points.append([i * spacing, j * spacing, k * spacing])
    points.sort(key=lambda point: point[0] ** 2 + point[1] ** 2 + point[2] ** 2)
    return points[:count]


def pair_distances(positions) -> list[float]:
    distances = []
    for i in range(len(positions)):
        for j in range(i + 1, len(positions)):
            delta = positions[i] - positions[j]
            distances.append(float((delta**2).sum() ** 0.5))
    return sorted(distances)


def case_for(count: int) -> dict:
    import numpy as np
    from ase import Atoms
    from ase.calculators.lj import LennardJones
    from ase.optimize import BFGS, FIRE

    start = np.array(fcc_fragment(count, 1.15))
    minima = {}
    for optimizer in (FIRE, BFGS):
        atoms = Atoms(f"H{count}", positions=start)
        atoms.calc = LennardJones(epsilon=1.0, sigma=1.0, rc=3.0)
        optimizer(atoms, logfile=None).run(fmax=1e-4, steps=20000)
        minima[optimizer.__name__] = {
            "energy": float(atoms.get_potential_energy()),
            "positions": atoms.get_positions(),
        }
    fire = minima["FIRE"]
    return {
        "name": f"lj{count}",
        "start": start.tolist(),
        "fire_energy": fire["energy"],
        "bfgs_energy": minima["BFGS"]["energy"],
        "fire_positions": fire["positions"].tolist(),
        "fire_pair_distances": pair_distances(fire["positions"]),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(13), case_for(38)]
    document = common.envelope(
        generator="scripts/reference/materials/lj_clusters.py",
        command="python scripts/reference/materials/lj_clusters.py",
        inputs=[],
        tool_versions=common.versions("ase"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "lj_clusters", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
