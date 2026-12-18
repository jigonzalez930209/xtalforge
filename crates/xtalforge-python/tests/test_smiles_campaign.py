"""1,000-molecule SMILES campaign against RDKit (Task 24.11.8)."""

import json
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
Chem = pytest.importorskip("rdkit.Chem")

ROOT = Path(__file__).parents[3]
FIXTURE = ROOT / "tests" / "reference" / "materials" / "smiles_chembl_1k.json"


def test_chembl_campaign_matches_the_recorded_rates() -> None:
    document = json.loads(FIXTURE.read_text(encoding="utf-8"))
    parse_ok = 0
    graph_matches = 0
    isomeric_matches = 0
    for case in document["cases"]:
        try:
            roundtrip = xtalforge.sketch_roundtrip(case["smiles"])
        except Exception:
            assert case["parse_ok"] is False
            continue
        assert case["parse_ok"] is True
        parse_ok += 1
        molecule = Chem.MolFromSmiles(case["smiles"])
        back = Chem.MolFromSmiles(roundtrip)
        if back is None:
            assert case["graph_match"] is False
            continue
        graph = Chem.MolToSmiles(
            molecule, isomericSmiles=False
        ) == Chem.MolToSmiles(back, isomericSmiles=False)
        isomeric = Chem.MolToSmiles(molecule) == Chem.MolToSmiles(back)
        assert graph == case["graph_match"]
        assert isomeric == case["isomeric_match"]
        graph_matches += int(graph)
        isomeric_matches += int(isomeric)
    summary = document["summary"]
    assert summary["total"] == 1000
    assert summary["rdkit_valid"] == 1000
    assert summary["parse_ok"] == parse_ok
    assert summary["graph_matches"] == graph_matches
    assert summary["isomeric_matches"] == isomeric_matches
    assert parse_ok >= 1000
    assert graph_matches >= 1000
    assert isomeric_matches >= 1000
