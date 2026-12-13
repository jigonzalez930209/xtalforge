"""OpenSMILES conformance cases (Task 24.11.13)."""

import json
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
Chem = pytest.importorskip("rdkit.Chem")

ROOT = Path(__file__).parents[3]
FIXTURE = ROOT / "tests" / "reference" / "materials" / "opensmiles.json"


def test_opensmiles_conformance() -> None:
    document = json.loads(FIXTURE.read_text(encoding="utf-8"))
    valid = 0
    invalid = 0
    for case in document["cases"]:
        smiles = case["smiles"]
        if not case["valid"]:
            with pytest.raises(Exception):
                xtalforge.sketch_roundtrip(smiles)
            invalid += 1
            continue
        roundtrip = xtalforge.sketch_roundtrip(smiles)
        molecule = Chem.MolFromSmiles(smiles)
        back = Chem.MolFromSmiles(roundtrip)
        assert back is not None, f"{smiles} -> {roundtrip}"
        assert Chem.MolToSmiles(molecule) == Chem.MolToSmiles(back), (
            f"{smiles} -> {roundtrip}"
        )
        valid += 1
    assert valid >= 39
    assert invalid >= 7
