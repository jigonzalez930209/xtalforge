"""CrystalNN exact coordination campaign (Task 24.4.4)."""

import json
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
pytest.importorskip("pymatgen")

ROOT = Path(__file__).parents[3]
FIXTURE = ROOT / "tests" / "reference" / "materials" / "crystal_nn_exact.json"


def test_campaign_summary() -> None:
    document = json.loads(FIXTURE.read_text(encoding="utf-8"))
    assert document["cutoff"] == 7.0
    assert document["summary"] == {
        "total": 55,
        "match": 44,
        "mismatch": 4,
        "failed": 1,
        "read_failed": 0,
        "skipped_large": 4,
        "skipped_disorder": 2,
        "mismatched_sites": 32,
    }


def test_six_l3_materials_match_pymatgen() -> None:
    document = json.loads(FIXTURE.read_text(encoding="utf-8"))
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


def test_exact_strategy_is_exposed() -> None:
    nacl = (ROOT / "tests" / "materials" / "nacl.cif").read_text(encoding="utf-8")
    shell = xtalforge.coordination(nacl, 0, strategy="crystalnn_exact")
    assert shell["number"] == 6
    assert len(shell["neighbors"]) == 6
