"""Carbon builders from ASE (Task 24.11.3)."""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

BOND = 1.42
GRAPHENE = [(1, 1), (2, 1), (3, 2), (4, 4)]
TOLERANCES = {
    "position_angstrom": 1e-6,
    "diameter_angstrom": 1e-6,
    "chiral_angle_degree": 1e-6,
    "atom_count_exact": 0.0,
}


def nanotube_case(n: int, m: int) -> dict:
    from ase.build import nanotube

    atoms = nanotube(n, m, length=1, bond=BOND)
    positions = [[round(float(value), 12) for value in row] for row in atoms.get_positions()]
    translation = float(atoms.cell[2, 2])
    angle = math.degrees(math.atan(math.sqrt(3.0) * n / (2.0 * m + n)))
    return {
        "kind": "nanotube",
        "n": n,
        "m": m,
        "count": len(atoms),
        "translation": round(translation, 12),
        "diameter": round(_diameter(atoms), 12),
        "chiral_angle": round(angle, 12),
        "positions": positions,
    }


def _diameter(atoms) -> float:
    positions = atoms.get_positions()
    radius = float(np.mean(np.linalg.norm(positions[:, :2], axis=1)))
    return 2.0 * radius


def graphene_case(nx: int, ny: int) -> dict:
    from ase.build import graphene

    a = BOND * math.sqrt(3.0)
    atoms = graphene(a=a, size=(nx, ny, 1), vacuum=0.0)
    distances = atoms.get_all_distances(mic=True)
    np.fill_diagonal(distances, np.inf)
    return {
        "kind": "graphene",
        "nx": nx,
        "ny": ny,
        "count": len(atoms),
        "lattice": round(a, 12),
        "bond": round(float(distances.min()), 12),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [graphene_case(nx, ny) for nx, ny in GRAPHENE]
    cases += [
        nanotube_case(n, m)
        for n in range(1, 21)
        for m in range(0, n + 1)
    ]
    document = common.envelope(
        generator="scripts/reference/materials/carbon_ase.py",
        command="python scripts/reference/materials/carbon_ase.py",
        inputs=[],
        tool_versions=common.versions("ase"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "carbon_ase", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
