"""Phonopy dispersion and thermal properties for LJ argon (Task 24.7.12)."""

from __future__ import annotations

import argparse
import math
import sys
from itertools import product
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

EPSILON = 0.0103
SIGMA = 3.4
CUTOFF = 4.5
NEAREST = 3.785
SUPERCELL = 3
Q_POINTS = [
    [0.0, 0.0, 0.0],
    [0.25, 0.25, 0.25],
    [0.5, 0.5, 0.5],
    [0.5, 0.0, 0.5],
    [0.5, 0.5, 0.0],
]
TEMPERATURE = 300.0
KJMOL_PER_EV = 96.48533212331002
JMOL_PER_EV = 96485.33212331002
TOLERANCES = {
    "frequency_cm": 0.01,
    "thermo_relative": 2e-6,
    "entropy_relative": 1e-5,
}


def lj_forces(supercell) -> np.ndarray:
    positions = np.array(supercell.positions)
    lattice = np.array(supercell.cell)
    forces = np.zeros_like(positions)
    for i in range(len(positions)):
        for j in range(len(positions)):
            for shift in product((-1, 0, 1), repeat=3):
                if i == j and shift == (0, 0, 0):
                    continue
                delta = positions[j] + np.array(shift) @ lattice - positions[i]
                distance = float(np.linalg.norm(delta))
                if distance <= 0.0 or distance >= CUTOFF:
                    continue
                inverse6 = (SIGMA / distance) ** 6
                inverse12 = inverse6 * inverse6
                magnitude = (
                    24.0 * EPSILON * (2.0 * inverse12 - inverse6) / (distance * distance)
                )
                forces[i] -= magnitude * delta
    return forces


def case() -> dict:
    from phonopy import Phonopy
    from phonopy.structure.atoms import PhonopyAtoms
    from phonopy.units import THzToCm

    d = NEAREST * np.sqrt(2.0) / 2.0
    cell = np.array([[0.0, d, d], [d, 0.0, d], [d, d, 0.0]])
    unitcell = PhonopyAtoms(symbols=["Ar"], cell=cell, scaled_positions=[[0.0, 0.0, 0.0]])
    phonon = Phonopy(
        unitcell,
        supercell_matrix=[[SUPERCELL, 0, 0], [0, SUPERCELL, 0], [0, 0, SUPERCELL]],
    )
    phonon.generate_displacements(distance=0.01)
    phonon.forces = [lj_forces(sc) for sc in phonon.supercells_with_displacements]
    phonon.produce_force_constants()
    frequencies = []
    for q in Q_POINTS:
        phonon.run_qpoints([q])
        values = phonon.get_qpoints_dict()["frequencies"][0]
        frequencies.append([float(value) * THzToCm for value in values])
    even = Phonopy(
        unitcell,
        supercell_matrix=[[2, 0, 0], [0, 2, 0], [0, 0, 2]],
    )
    even.generate_displacements(distance=0.01)
    even.forces = [lj_forces(sc) for sc in even.supercells_with_displacements]
    even.produce_force_constants()
    even_frequencies = []
    for q in Q_POINTS:
        even.run_qpoints([q])
        values = even.get_qpoints_dict()["frequencies"][0]
        even_frequencies.append([float(value) * THzToCm for value in values])
    phonon.run_mesh([4, 4, 4])
    phonon.run_thermal_properties(t_min=TEMPERATURE, t_max=TEMPERATURE, t_step=1.0)
    thermal = phonon.get_thermal_properties_dict()
    mesh_frequencies = [
        [float(value) * THzToCm for value in row] for row in phonon.mesh.frequencies
    ]
    mesh_weights = [int(value) for value in phonon.mesh.weights]
    bins = 100
    sigma = 5.0
    low = 0.0
    high = 80.0
    step = (high - low) / bins
    density = [0.0] * bins
    for row, weight in zip(mesh_frequencies, mesh_weights):
        for frequency in row:
            for index in range(bins):
                center = low + (index + 0.5) * step
                offset = center - frequency
                density[index] += weight * math.exp(
                    -offset * offset / (2.0 * sigma * sigma)
                )
    area = sum(density) * step
    if area > 0.0:
        density = [value / area for value in density]
    return {
        "name": "lj-argon",
        "nearest": NEAREST,
        "epsilon": EPSILON,
        "sigma": SIGMA,
        "cutoff": CUTOFF,
        "supercell": [SUPERCELL, SUPERCELL, SUPERCELL],
        "q_points": Q_POINTS,
        "frequencies": frequencies,
        "even_supercell": {
            "supercell": [2, 2, 2],
            "frequencies": even_frequencies,
        },
        "force_constant_00": phonon.force_constants[0, 0].tolist(),
        "mesh_frequencies": mesh_frequencies,
        "mesh_weights": mesh_weights,
        "dos": {
            "bins": bins,
            "sigma": sigma,
            "min": low,
            "max": high,
            "unweighted": density,
            "weighted": density,
        },
        "thermal": {
            "temperature": TEMPERATURE,
            "free_energy_ev": float(thermal["free_energy"][0]) / KJMOL_PER_EV,
            "entropy_ev_k": float(thermal["entropy"][0]) / JMOL_PER_EV,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/phonopy_argon.py",
        command="python scripts/reference/materials/phonopy_argon.py",
        inputs=[],
        tool_versions=common.versions("phonopy"),
        tolerances=TOLERANCES,
        cases=[case()],
    )
    return common.finish("materials", "phonopy_argon", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
