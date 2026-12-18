"""Bond-valence and oxidation-state validation (Task 24.4.3)."""

from __future__ import annotations

import json
from collections import Counter
from pathlib import Path

import pytest

import xtalforge

ROOT = Path(__file__).resolve().parents[3]
CASE = json.loads((ROOT / "tests/reference/local/bond_valence.json").read_text())["cases"][0]


def text(material: dict) -> str:
    return (ROOT / material["file"]).read_text()


def test_bond_valence_sums_match_pymatgen() -> None:
    worst = 0.0
    for material in CASE["materials"]:
        report = xtalforge.bond_valence_sums(text(material), cutoff=5.0)
        expected = sorted(site["bvs"] for site in material["sites"])
        actual = sorted(site["bvs"] for site in report["sites"])
        assert len(actual) == len(expected)
        worst = max(worst, max(abs(a - b) for a, b in zip(actual, expected)))
    # The CIF parser rounds ideal coordinates differently from pymatgen.
    assert worst <= 1e-3


def test_oxidation_states_match_pymatgen_where_assignable() -> None:
    compared = 0
    for material in CASE["materials"]:
        if material["states"] is None:
            continue
        compared += 1
        report = xtalforge.oxidation_states(text(material), cutoff=5.0)
        expected = Counter(
            (site["element"], state)
            for site, state in zip(material["sites"], material["states"])
        )
        actual = Counter((site["element"], site["state"]) for site in report["sites"])
        assert actual == expected, material["slug"]
    assert compared == 24


def test_magnetite_is_site_resolved() -> None:
    material = next(item for item in CASE["materials"] if item["slug"] == "fe3o4")
    report = xtalforge.oxidation_states(text(material), cutoff=5.0)
    counts = Counter(
        (site["element"], site["state"]) for site in report["sites"]
    )
    assert counts[("Fe", 2)] == 8
    assert counts[("Fe", 3)] == 16
    assert abs(report["average_by_element"]["Fe"] - 8.0 / 3.0) <= 1e-3
    assert report["neutral"] is True


def test_invalid_options_are_rejected() -> None:
    material = CASE["materials"][0]
    with pytest.raises(xtalforge.InputError):
        xtalforge.bond_valence_sums(text(material), cutoff=0.0)
