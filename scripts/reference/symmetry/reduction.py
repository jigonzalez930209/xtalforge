"""Niggli, Delaunay and Minkowski reduced cells (Task 24.3.2).

spglib supplies Niggli and Delaunay reductions and ASE supplies Minkowski.
The catalogue plus 10,000 seeded skewed cells are recorded as sorted
parameters; the reduced form is compared up to row permutation and sign.
cctbx is not installed in the reference environment.
"""

from __future__ import annotations

import argparse
import math
import random
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SEED = 20261210
COUNT = 10_000
MATERIALS = common.ROOT / "tests" / "materials" / "materials.json"
TOLERANCES = {
    "angle_deg": 1e-6,
    "length_A": 1e-6,
    "volume_relative": 1e-6,
}


def parameters(lattice) -> list[float]:
    import numpy as np

    rows = np.asarray(lattice, dtype=float)
    lengths = np.linalg.norm(rows, axis=1)
    angles = []
    for first, second in ((0, 1), (0, 2), (1, 2)):
        cosine = float(np.dot(rows[first], rows[second]) / (lengths[first] * lengths[second]))
        angles.append(math.degrees(math.acos(max(-1.0, min(1.0, cosine)))))
    return [float(value) for value in lengths] + angles


def sorted_parameters(lattice) -> list[float]:
    values = parameters(lattice)
    return sorted(values[:3]) + sorted(values[3:])


def reductions(lattice) -> dict | None:
    import spglib
    from ase.geometry import minkowski_reduce

    niggli = spglib.niggli_reduce(lattice, eps=1e-5)
    delaunay = spglib.delaunay_reduce(lattice, eps=1e-5)
    if niggli is None or delaunay is None:
        return None
    minkowski, _ = minkowski_reduce(lattice, pbc=True)
    return {
        "niggli": sorted_parameters(niggli),
        "delaunay": sorted_parameters(delaunay),
        "minkowski": sorted_parameters(minkowski),
    }


def random_cell(rng: random.Random) -> list[list[float]]:
    import numpy as np

    lengths = [
        10.0 ** rng.uniform(math.log10(1.5), math.log10(20.0)) for _ in range(3)
    ]
    angles = [rng.uniform(30.0, 150.0) for _ in range(3)]
    a, b, c = lengths
    alpha, beta, gamma = (math.radians(value) for value in angles)
    rows = np.array(
        [
            [a, 0.0, 0.0],
            [b * math.cos(gamma), b * math.sin(gamma), 0.0],
            [
                c * math.cos(beta),
                c * (math.cos(alpha) - math.cos(beta) * math.cos(gamma))
                / max(math.sin(gamma), 1e-9),
                0.0,
            ],
        ]
    )
    rows[2][2] = math.sqrt(max(0.0, c * c - rows[2][0] ** 2 - rows[2][1] ** 2))
    return rows.tolist()


def build() -> tuple[list[dict], list[Path]]:
    import ase.io
    import json
    import numpy as np

    cases = []
    inputs = []
    for material in json.loads(MATERIALS.read_text())["materials"]:
        path = common.ROOT / material["file"]
        atoms = ase.io.read(str(path))
        lattice = np.asarray(atoms.cell, dtype=float).tolist()
        reduced = reductions(lattice)
        if reduced is None:
            continue
        inputs.append(path)
        cases.append(
            {
                "slug": material["slug"],
                "kind": "material",
                "lattice": lattice,
                **reduced,
            }
        )
    rng = random.Random(SEED)
    generated = 0
    attempts = 0
    while generated < COUNT:
        attempts += 1
        lattice = random_cell(rng)
        if abs(np.linalg.det(lattice)) < 1e-3:
            continue
        reduced = reductions(lattice)
        if reduced is None:
            continue
        cases.append(
            {
                "slug": f"generated_{generated:05}",
                "kind": "generated",
                "lattice": lattice,
                **reduced,
            }
        )
        generated += 1
    print(f"generated {generated} cells in {attempts} attempts", file=sys.stderr)
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/symmetry/reduction.py",
        command=f"python scripts/reference/symmetry/reduction.py (seed {SEED})",
        inputs=inputs,
        tool_versions=common.versions("spglib", "ase", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("symmetry", "reduction", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
