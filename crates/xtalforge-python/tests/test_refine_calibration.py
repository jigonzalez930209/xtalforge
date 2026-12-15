"""Rietveld esd calibration on 200 seeded Poisson patterns (Task 24.5.16)."""

from pathlib import Path

import numpy as np
import pytest

xtalforge = pytest.importorskip("xtalforge")

ROOT = Path(__file__).parents[3]
SI = (ROOT / "docs" / "public" / "samples" / "Si.cif").read_text(encoding="utf-8")
TRUTH_A = 5.430941
START = SI.replace(
    "_cell_length_a                   5.430941",
    "_cell_length_a                   5.434000",
)
SEEDS = 200


def _pattern_points() -> list[tuple[float, float]]:
    pattern = xtalforge.pxrd(SI, "cu-ka", 60.0, 0.05)
    return [
        (float(two_theta), float(intensity))
        for two_theta, intensity in pattern["points"]
        if two_theta >= 25.0
    ]


def test_200_seeded_poisson_patterns_have_calibrated_cell_z_scores() -> None:
    points = _pattern_points()
    maximum = max(intensity for _, intensity in points)
    rates = [5.0 + 200.0 * (intensity / maximum) for _, intensity in points]
    z_scores = []
    for seed in range(SEEDS):
        rng = np.random.default_rng(seed)
        counts = rng.poisson(rates)
        observed = "\n".join(
            f"{two_theta:.5f} {count:.1f}"
            for (two_theta, _), count in zip(points, counts)
        )
        result = xtalforge.powder_refine(
            START,
            observed,
            refine_positions=False,
            refine_adps=False,
            refine_cell=True,
        )
        assert result["converged"]
        parameters = dict(result["parameters"])
        esds = dict(result["parameter_esds"])
        z_scores.append((parameters["cell.0"] - TRUTH_A) / esds["cell.0"])
    z = np.asarray(z_scores)
    assert np.all(np.isfinite(z))
    mean = float(z.mean())
    std = float(z.std(ddof=1))
    assert abs(mean) <= 0.15, f"mean z = {mean}"
    assert abs(std - 1.0) <= 0.15, f"std z = {std}"
