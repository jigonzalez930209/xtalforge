"""Voronoi validation against the Voro++ fixture (Task 24.4.2)."""

from __future__ import annotations

import json
import math
from pathlib import Path

import pytest

import xtalforge

ROOT = Path(__file__).resolve().parents[3]
CASE = json.loads((ROOT / "tests/reference/local/voronoi.json").read_text())["cases"][0]


def material_text(material: dict) -> str:
    return (ROOT / material["file"]).read_text()


def test_ordinary_cells_match_voro() -> None:
    worst = 0.0
    for material in CASE["materials"]:
        report = xtalforge.voronoi(material_text(material), cutoff=10.0)
        expected = sorted(cell["volume"] for cell in material["ordinary"])
        actual = sorted(cell["volume"] for cell in report["cells"])
        assert len(actual) == len(expected)
        worst = max(worst, max(abs(a - b) for a, b in zip(actual, expected)))
        relative = abs(report["total_volume"] - material["volume"]) / material["volume"]
        assert relative <= 1e-9
    # Voro++ prints six significant digits, so a ~100 A^3 cell carries 1e-3.
    assert worst <= 2e-3


def test_radical_cells_match_voro() -> None:
    worst = 0.0
    for material in CASE["materials"]:
        radii = [site["radius"] for site in material["sites"]]
        report = xtalforge.radical_voronoi(
            material_text(material), radii=radii, cutoff=10.0
        )
        expected = sorted(cell["volume"] for cell in material["radical"])
        actual = sorted(cell["volume"] for cell in report["cells"])
        assert len(actual) == len(expected)
        worst = max(worst, max(abs(a - b) for a, b in zip(actual, expected)))
        relative = abs(report["total_volume"] - material["volume"]) / material["volume"]
        assert relative <= 1e-9
    # Voro++ prints six significant digits, so a ~100 A^3 cell carries 1e-3.
    assert worst <= 2e-3


def test_radical_rejects_invalid_input() -> None:
    text = material_text(CASE["materials"][0])
    count = len(CASE["materials"][0]["sites"])
    with pytest.raises(xtalforge.InputError):
        xtalforge.radical_voronoi(text, radii=[1.0] * (count + 1))
    with pytest.raises(xtalforge.InputError):
        xtalforge.radical_voronoi(text, radii=[-1.0] * count)
    with pytest.raises(xtalforge.InputError):
        xtalforge.radical_voronoi(text, radii=[math.nan] * count)
