"""Streaming ChemBL ETKDG+MMFF geometry campaign (Task 24.11.16)."""

import json
from pathlib import Path

import pytest

ROOT = Path(__file__).parents[3]
FIXTURE = ROOT / "tests" / "reference" / "materials" / "chembl_geometry.json"
TOLERANCES = {"bond_angstrom": 0.05, "angle_degree": 5.0}


def test_chembl_geometry_summary() -> None:
    pytest.importorskip("rdkit")
    document = json.loads(FIXTURE.read_text(encoding="utf-8"))
    assert document["tolerances"] == TOLERANCES
    summary = document["summary"]
    assert summary["total"] == 1000
    assert summary["ok"] == 643
    assert summary["passed"] == 0
    assert summary["skipped_large"] == 343
    assert summary["embed_failed"] == 5
    assert summary["other_failed"] == 9
    assert summary["pass_rate"] == 0.0
    for case in document["cases"]:
        assert "positions" not in case
        if case["status"] == "ok":
            assert case["bond_error"] > TOLERANCES["bond_angstrom"]
            assert case["angle_error"] > TOLERANCES["angle_degree"]
