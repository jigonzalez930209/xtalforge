"""LJ argon liquid RDF and diffusion from ASE (Task 24.7.14)."""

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
NEAREST = 4.11
TEMPERATURE = 120.0
TIME_STEP_FS = 5.0
STEPS = 20_000
FRAME_EVERY = 50
R_MAX = 5.0
BIN_WIDTH = 0.05
TOLERANCES = {"rdf_absolute": 0.3, "diffusion_relative": 0.3}


def fcc_supercell() -> tuple[np.ndarray, np.ndarray]:
    d = NEAREST * np.sqrt(2.0) / 2.0
    primitive = np.array([[0.0, d, d], [d, 0.0, d], [d, d, 0.0]])
    cell = 3.0 * primitive
    scaled = []
    for i in range(3):
        for j in range(3):
            for k in range(3):
                scaled.append([i / 3.0, j / 3.0, k / 3.0])
    return cell, np.array(scaled)


def rdf(frames: list[np.ndarray], cell: np.ndarray) -> tuple[list[float], list[float]]:
    bins = int(np.ceil(R_MAX / BIN_WIDTH))
    counts = np.zeros(bins)
    volume = abs(np.linalg.det(cell))
    inverse = np.linalg.inv(cell)
    for positions in frames:
        for i in range(len(positions)):
            for j in range(i + 1, len(positions)):
                delta = positions[j] - positions[i]
                frac = delta @ inverse
                frac -= np.round(frac)
                distance = np.linalg.norm(frac @ cell)
                index = int(distance / BIN_WIDTH)
                if index < bins:
                    counts[index] += 2.0
    density = len(frames[0]) / volume
    r = []
    g = []
    for index in range(bins):
        lower = index * BIN_WIDTH
        upper = lower + BIN_WIDTH
        shell = 4.0 * np.pi / 3.0 * (upper**3 - lower**3)
        r.append(0.5 * (lower + upper))
        g.append(counts[index] / (len(frames) * len(frames[0]) * density * shell))
    return r, g


def msd(frames: list[np.ndarray], cell: np.ndarray) -> tuple[list[int], list[float]]:
    inverse = np.linalg.inv(cell)
    unwrapped = [frames[0]]
    for previous, current in zip(frames, frames[1:]):
        delta = current - previous
        frac = delta @ inverse
        frac -= np.round(frac)
        unwrapped.append(unwrapped[-1] + frac @ cell)
    lags = [1, 2, 4, 8, 16, 32, 64, 100]
    values = []
    for lag in lags:
        squared = []
        for start in range(len(unwrapped) - lag):
            delta = unwrapped[start + lag] - unwrapped[start]
            squared.extend((delta * delta).sum(axis=1).tolist())
        values.append(float(np.mean(squared)))
    return lags, values


def diffusion(lags: list[int], values: list[float]) -> float:
    selected = [(lag, value) for lag, value in zip(lags, values) if lag >= 20]
    times = np.array([lag * FRAME_EVERY * TIME_STEP_FS for lag, _ in selected])
    squared = np.array([value for _, value in selected])
    slope = float(np.polyfit(times, squared, 1)[0])
    return slope / 6.0


def case() -> dict:
    from ase import Atoms, units
    from ase.calculators.lj import LennardJones
    from ase.md.langevin import Langevin
    from ase.md.velocitydistribution import MaxwellBoltzmannDistribution

    np.random.seed(7)
    cell, _ = fcc_supercell()
    inverse = np.linalg.inv(cell)
    generator = np.random.default_rng(7)
    positions = []
    while len(positions) < 27:
        candidate = generator.random(3) @ cell
        separated = True
        for other in positions:
            delta = candidate - other
            fraction = delta @ inverse
            fraction -= np.round(fraction)
            if np.linalg.norm(fraction @ cell) < 2.8:
                separated = False
                break
        if separated:
            positions.append(candidate)
    atoms = Atoms("Ar27", cell=cell, positions=positions, pbc=True)
    atoms.calc = LennardJones(epsilon=EPSILON, sigma=SIGMA, rc=CUTOFF)
    MaxwellBoltzmannDistribution(
        atoms, temperature_K=TEMPERATURE, rng=np.random.default_rng(11)
    )
    equilibration = Langevin(
        atoms,
        timestep=2.0 * units.fs,
        temperature_K=TEMPERATURE,
        friction=0.01,
    )
    equilibration.run(10_000)
    initial = atoms.get_positions().copy()
    MaxwellBoltzmannDistribution(
        atoms, temperature_K=TEMPERATURE, rng=np.random.default_rng(13)
    )
    dynamics = Langevin(
        atoms,
        timestep=TIME_STEP_FS * units.fs,
        temperature_K=TEMPERATURE,
        friction=0.01,
    )
    frames = []
    for step in range(STEPS + 1):
        if step % FRAME_EVERY == 0:
            frames.append(atoms.get_positions().copy())
        dynamics.run(1)
    r, g = rdf(frames, cell)
    lags, values = msd(frames, cell)
    return {
        "name": "lj-argon-liquid",
        "epsilon": EPSILON,
        "sigma": SIGMA,
        "cutoff": CUTOFF,
        "nearest": NEAREST,
        "temperature": TEMPERATURE,
        "time_step_fs": TIME_STEP_FS,
        "steps": STEPS,
        "frame_every": FRAME_EVERY,
        "cell": cell.tolist(),
        "initial_positions": initial.tolist(),
        "r": r,
        "g": g,
        "lags": lags,
        "msd": values,
        "diffusion_angstrom2_per_fs": diffusion(lags, values),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/md_transport.py",
        command="python scripts/reference/materials/md_transport.py",
        inputs=[],
        tool_versions=common.versions("ase"),
        tolerances=TOLERANCES,
        cases=[case()],
    )
    return common.finish("materials", "md_transport", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
