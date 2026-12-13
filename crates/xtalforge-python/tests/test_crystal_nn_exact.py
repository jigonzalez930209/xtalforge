"""Coordination campaign against pymatgen (Task 24.4.4)."""

import json
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
pytest.importorskip("pymatgen")

ROOT = Path(__file__).parents[3]
FIXTURE = ROOT / "tests" / "reference" / "materials" / "crystal_nn_exact.json"
SKIPPED = {"skipped_large", "skipped_disorder", "skipped_degenerate"}


def fixture() -> dict:
    return json.loads(FIXTURE.read_text(encoding="utf-8"))


def test_campaign_summary() -> None:
    document = fixture()
    assert document["cutoff"] == 7.0
    assert document["minimum_distance_tolerance"] == 0.1
    assert document["summary"] == {
        "total": 55,
        "match": 48,
        "mismatch": 0,
        "failed": 0,
        "read_failed": 0,
        "skipped_large": 4,
        "skipped_disorder": 2,
        "skipped_degenerate": 1,
        "crystalnn_sites": 0,
        "weight_sites": 4,
        "minimum_distance_sites": 0,
        "voronoi_sites": 0,
        "max_weight_delta": 0.002,
    }


def test_six_l3_materials_match_pymatgen() -> None:
    document = fixture()
    names = {
        "si.cif",
        "nacl.cif",
        "cscl.cif",
        "caf2.cif",
        "rutile.cif",
        "srtio3.cif",
    }
    seen = set()
    for case in document["cases"]:
        name = Path(case["path"]).name
        if name not in names:
            continue
        seen.add(name)
        assert case["status"] == "ok", case
        assert case["expected"] == case["actual"]
    assert seen == names


def test_every_measured_case_matches_pymatgen() -> None:
    for case in fixture()["cases"]:
        if case["status"] in SKIPPED:
            continue
        assert case["status"] == "ok", case
        assert case["crystalnn_mismatches"] == [], case["path"]
        assert case["minimum_distance_mismatches"] == [], case["path"]
        assert case["voronoi_mismatches"] == [], case["path"]


def test_weight_residual_is_confined_to_avipax() -> None:
    document = fixture()
    weighted = [case for case in document["cases"] if case["weight_mismatches"]]
    assert len(weighted) == 1
    assert Path(weighted[0]["path"]).name == "AVIPAX_clean_pacman.cif"
    assert len(weighted[0]["weight_mismatches"]) == 4
    assert weighted[0]["max_weight_delta"] == 0.002


def test_degenerate_hbn_is_recorded_as_skipped() -> None:
    cases = {Path(case["path"]).name: case for case in fixture()["cases"]}
    assert cases["hbn.cif"]["status"] == "skipped_degenerate"


def test_exact_strategies_are_exposed() -> None:
    nacl = (ROOT / "tests" / "materials" / "nacl.cif").read_text(encoding="utf-8")
    shell = xtalforge.coordination(
        nacl, 0, strategy="crystalnn_exact", cutoff=7.0
    )
    assert shell["number"] == 6
    assert len(shell["neighbors"]) == 6

    faces = xtalforge.coordination(
        nacl, 0, strategy="voronoi_exact", cutoff=7.0, solid_angle=0.0
    )
    assert faces["number"] == 6
    assert len(faces["neighbors"]) == 6
