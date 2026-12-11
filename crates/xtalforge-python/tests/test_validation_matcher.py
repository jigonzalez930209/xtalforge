"""Reference validation of the Phase 9 matcher and alignment (Task 24.4.1)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import xtalforge

ROOT = Path(__file__).resolve().parents[3]
FIXTURE = ROOT / "tests" / "reference" / "symmetry" / "matcher.json"
CASE = json.loads(FIXTURE.read_text())["cases"][0]


def text(relative: str) -> str:
    return (ROOT / relative).read_text()


def test_matcher_confusion_matrix_and_rms() -> None:
    failures = []
    for pair in CASE["pairs"]:
        first = text(pair["first"])
        second = text(pair["second"])
        outcome = xtalforge.match_structures(
            first,
            second,
            ltol=0.2,
            stol=0.3,
            angle_tol=5.0,
            allow_supercell=True,
        )
        assert outcome["matched"] == pair["matched"], pair
        if not pair["matched"] or pair["rms"] is None:
            continue
        tolerance = pair.get("rms_tolerance", 1e-6)
        error = outcome["rms"] - pair["rms"]
        if pair["kind"].startswith("rattled"):
            error = max(error, 0.0)
        if abs(error) > tolerance:
            failures.append((pair["first"], pair["second"], outcome["rms"], pair["rms"]))
    assert not failures, failures


def test_group_structures_matches_pymatgen_classes() -> None:
    texts = [text(relative) for relative in CASE["group_files"]]
    result = xtalforge.group_structures(texts, ltol=0.2, stol=0.3)
    actual = sorted(sorted(group) for group in result["groups"])
    expected = sorted(sorted(group) for group in CASE["groups"])
    assert result["n_structures"] == len(texts)
    assert actual == expected


def test_periodic_rmsd_matches_pymatgen_minimum_image() -> None:
    worst = 0.0
    for case in CASE["periodic"]:
        rms = xtalforge.periodic_rmsd(
            text(case["first"]), text(case["second"]), case["mapping"]
        )
        worst = max(worst, abs(rms - case["rms"]))
    assert worst <= 1e-6


def test_kabsch_matches_scipy_and_rdkit() -> None:
    worst = 0.0
    for case in CASE["kabsch"]:
        alignment = xtalforge.kabsch_alignment(case["points"], case["reference"])
        worst = max(worst, abs(alignment["rmsd"] - case["rms"]))
        for actual, expected in zip(alignment["aligned"], case["aligned"]):
            worst = max(worst, max(abs(a - b) for a, b in zip(actual, expected)))
        for actual, expected in zip(alignment["translation"], case["translation"]):
            worst = max(worst, abs(actual - expected))
    for case in CASE["rdkit"]:
        alignment = xtalforge.kabsch_alignment(case["points"], case["reference"])
        for actual, expected in zip(alignment["aligned"], case["aligned"]):
            worst = max(worst, max(abs(a - b) for a, b in zip(actual, expected)))
    assert worst <= 1e-10


def test_matcher_errors_on_invalid_tolerances() -> None:
    sample = text(CASE["pairs"][0]["first"])
    with pytest.raises(xtalforge.InputError):
        xtalforge.match_structures(sample, sample, ltol=-1.0)
