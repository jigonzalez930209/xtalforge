"""Johnson, Zollweg and Gubbins (1993) Lennard-Jones equation of state."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

# Table 10 of Johnson, Zollweg and Gubbins, Mol. Phys. 78, 591 (1993).
X = (
    0.8623085097507421, 2.976218765822098, -8.402230115796038,
    0.1054136629203555, -0.8564583828174598,
    1.582759470107601, 0.7639421948305453, 1.753173414312048,
    2798.291772190376, -0.048394220260857657,
    0.9963265197721935, -36.98000291272493, 20.84012299434647,
    83.05402124717285, -957.4799715203068,
    -147.7746229234994, 63.98607852471505, 16.03993673294834,
    68.05916615864377,
    -2791.293578795945, -6.245128304568454, -8116.836104958410,
    14.88735559561229, -10593.46754655084,
    -113.1607632802822, -8867.771540418822, -39.86982844450543,
    -4689.270299917261, 259.3535277438717,
    -2694.523589434903, -721.8487631550215, 172.1802063863269,
)
A_TERMS = (
    (0, 0, 1.0), (0, 1, 0.5), (0, 2, 0.0), (0, 3, -1.0), (0, 4, -2.0),
    (1, 5, 1.0), (1, 6, 0.0), (1, 7, -1.0), (1, 8, -2.0),
    (2, 9, 1.0), (2, 10, 0.0), (2, 11, -1.0),
    (3, 12, 0.0),
    (4, 13, -1.0), (4, 14, -2.0),
    (5, 15, -1.0),
    (6, 16, -1.0), (6, 17, -2.0),
    (7, 18, -2.0),
)
B_TERMS = (
    (0, 19, -2.0), (0, 20, -3.0),
    (1, 21, -2.0), (1, 22, -4.0),
    (2, 23, -2.0), (2, 24, -3.0),
    (3, 25, -2.0), (3, 26, -4.0),
    (4, 27, -2.0), (4, 28, -3.0),
    (5, 29, -2.0), (5, 30, -3.0), (5, 31, -4.0),
)
GAMMA = 3.0
TEMPERATURES = [0.8, 1.0, 1.2, 1.5, 2.0]
DENSITIES = [0.05, 0.2, 0.4, 0.6, 0.8]
TOLERANCES = {"pressure_relative": 1e-10, "critical_absolute": 1e-3}


def coefficients(terms, count: int, temperature: float) -> list[float]:
    values = [0.0] * count
    for index, coefficient, power in terms:
        values[index] += X[coefficient] * temperature**power
    return values


def pressure(density: float, temperature: float) -> float:
    a = coefficients(A_TERMS, 8, temperature)
    b = coefficients(B_TERMS, 6, temperature)
    exp = np.exp(-GAMMA * density * density)
    g = [(1.0 - exp) / (2.0 * GAMMA)]
    for index in range(1, 6):
        g.append(
            -(exp * density ** (2 * index) - 2 * index * g[index - 1]) / (2.0 * GAMMA)
        )
    dg = [-(-2.0 * GAMMA * density * exp) / (2.0 * GAMMA)]
    for index in range(1, 6):
        dg.append(
            -(
                (-2.0 * GAMMA * density * exp) * density ** (2 * index)
                + 2 * index * exp * density ** (2 * index - 1)
                - 2 * index * dg[index - 1]
            )
            / (2.0 * GAMMA)
        )
    derivative = sum(a[index] * density**index for index in range(8))
    derivative += sum(b[index] * dg[index] for index in range(6))
    return density * temperature + density * density * derivative


def spinodals(temperature: float) -> list[float]:
    grid = np.linspace(0.02, 0.7, 3000)
    values = [
        (pressure(point + 1e-6, temperature) - pressure(point - 1e-6, temperature))
        / 2e-6
        for point in grid
    ]
    roots = []
    for index in range(len(grid) - 1):
        if values[index] * values[index + 1] < 0.0:
            roots.append(
                brentq(
                    lambda density: (
                        pressure(density + 1e-6, temperature)
                        - pressure(density - 1e-6, temperature)
                    )
                    / 2e-6,
                    grid[index],
                    grid[index + 1],
                )
            )
    return roots


def critical_point() -> dict:
    low, high = 1.30, 1.32
    for _ in range(60):
        middle = 0.5 * (low + high)
        if len(spinodals(middle)) >= 2:
            low = middle
        else:
            high = middle
    roots = spinodals(low)
    density = 0.5 * (roots[0] + roots[1])
    return {
        "density": float(density),
        "temperature": float(low),
        "pressure": float(pressure(density, low)),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    points = [
        {
            "density": density,
            "temperature": temperature,
            "pressure": float(pressure(density, temperature)),
        }
        for temperature in TEMPERATURES
        for density in DENSITIES
    ]
    document = common.envelope(
        generator="scripts/reference/materials/lj_eos.py",
        command="python scripts/reference/materials/lj_eos.py",
        inputs=[],
        tool_versions=common.versions("numpy", "scipy"),
        tolerances=TOLERANCES,
        cases=[{"name": "johnson-1993", "critical": critical_point(), "points": points}],
    )
    return common.finish("materials", "lj_eos", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
