"""RDF and fingerprint validation (Task 24.4.5)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

import xtalforge

ROOT = Path(__file__).resolve().parents[3]
RDF_CASE = json.loads((ROOT / "tests/reference/core/rdf.json").read_text())


def text(relative: str) -> str:
    return (ROOT / relative).read_text()


def test_rdf_matches_ase_at_1e9() -> None:
    for case in RDF_CASE["cases"]:
        report = xtalforge.radial_distribution(
            text(case["file"]),
            rmax=case["r_max"],
            bin=case["bin_width"],
            smoothing=0,
        )
        actual = report["total"]
        expected = case["rdf"]
        assert len(actual) == len(expected)
        worst = max(abs(a - b) for a, b in zip(actual, expected))
        assert worst <= 1e-9, (case["file"], worst)


def test_fingerprint_is_invariant_to_the_cell_choice() -> None:
    source = text("tests/materials/variants/si/source.cif")
    for kind in ["primitive", "conventional", "origin_shift", "rotated_frame"]:
        variant = text(f"tests/materials/variants/si/{kind}.cif")
        assert xtalforge.fingerprint_similarity(source, variant) >= 0.999


def test_fingerprint_separates_polymorphs() -> None:
    anatase = text("tests/materials/anatase.cif")
    rutile = text("tests/materials/rutile.cif")
    assert xtalforge.fingerprint_similarity(anatase, rutile) < 0.95


def test_rdf_rejects_invalid_ranges() -> None:
    with pytest.raises(xtalforge.InputError):
        xtalforge.radial_distribution(text("tests/corpus/simple/Si.cif"), rmax=0.0)
