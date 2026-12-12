"""Lennard-Jones argon molecular dynamics from ASE (Task 24.7.6)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

EPSILON = 0.0103
SIGMA = 3.4
CUTOFF = 6.0
NEAREST = 3.85
TIME_STEP_FS = 1.0
STEPS = 50
TOLERANCES = {"trajectory_angstrom": 1e-6}


def supercell() -> tuple[np.ndarray, np.ndarray]:
    d = NEAREST * np.sqrt(2.0) / 2.0
    primitive = np.array([[0.0, d, d], [d, 0.0, d], [d, d, 0.0]])
    cell = 2.0 * primitive
    scaled = []
    for i in range(2):
        for j in range(2):
            for k in range(2):
                scaled.append([i / 2.0, j / 2.0, k / 2.0])
    return cell, np.array(scaled)


def nve_trajectory() -> dict:
    from ase import Atoms, units
    from ase.calculators.lj import LennardJones
    from ase.md.verlet import VelocityVerlet

    cell, scaled = supercell()
    atoms = Atoms("Ar8", cell=cell, scaled_positions=scaled, pbc=True)
    rng = np.random.default_rng(7)
    atoms.positions += rng.normal(0.0, 0.03, size=atoms.positions.shape)
    initial = atoms.positions.copy()
    atoms.calc = LennardJones(epsilon=EPSILON, sigma=SIGMA, rc=CUTOFF)
    dynamics = VelocityVerlet(atoms, timestep=TIME_STEP_FS * units.fs)
    trajectory = [atoms.get_scaled_positions().copy()]
    for _ in range(STEPS):
        dynamics.run(1)
        trajectory.append(atoms.get_scaled_positions().copy())
    return {
        "name": "nve-trajectory",
        "epsilon": EPSILON,
        "sigma": SIGMA,
        "cutoff": CUTOFF,
        "cell": cell.tolist(),
        "initial_positions": initial.tolist(),
        "time_step_fs": TIME_STEP_FS,
        "steps": STEPS,
        "trajectory": [frame.tolist() for frame in trajectory],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/md_argon.py",
        command="python scripts/reference/materials/md_argon.py",
        inputs=[],
        tool_versions=common.versions("ase"),
        tolerances=TOLERANCES,
        cases=[nve_trajectory()],
    )
    return common.finish("materials", "md_argon", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
