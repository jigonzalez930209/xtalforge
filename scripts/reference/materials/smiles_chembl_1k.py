"""1,000-molecule SMILES campaign against RDKit (Task 24.11.8)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SOURCE = Path("/home/alukard/github/sci-form/data/chembl_1k_practical.smi")
OUTPUT = common.ROOT / "tests/reference/materials/smiles_chembl_1k.json"
TOLERANCES = {"parse_rate": 0.0, "graph_rate": 0.0, "isomeric_rate": 0.0}


def campaign() -> dict:
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    import xtalforge

    lines = [line.split("\t")[0] for line in SOURCE.read_text().splitlines() if line.strip()]
    cases = []
    for smiles in lines:
        molecule = Chem.MolFromSmiles(smiles)
        entry = {
            "smiles": smiles,
            "rdkit_valid": molecule is not None,
            "parse_ok": False,
            "roundtrip": None,
            "graph_match": False,
            "isomeric_match": False,
            "error": None,
        }
        if molecule is None:
            cases.append(entry)
            continue
        try:
            roundtrip = xtalforge.sketch_roundtrip(smiles)
        except Exception as error:  # noqa: BLE001 - the campaign records the message
            entry["error"] = str(error).split(":", 1)[-1].strip()[:80]
            cases.append(entry)
            continue
        entry["parse_ok"] = True
        entry["roundtrip"] = roundtrip
        back = Chem.MolFromSmiles(roundtrip)
        if back is not None:
            entry["graph_match"] = Chem.MolToSmiles(
                molecule, isomericSmiles=False
            ) == Chem.MolToSmiles(back, isomericSmiles=False)
            entry["isomeric_match"] = Chem.MolToSmiles(molecule) == Chem.MolToSmiles(back)
        cases.append(entry)
    summary = {
        "total": len(cases),
        "rdkit_valid": sum(case["rdkit_valid"] for case in cases),
        "parse_ok": sum(case["parse_ok"] for case in cases),
        "graph_matches": sum(case["graph_match"] for case in cases),
        "isomeric_matches": sum(case["isomeric_match"] for case in cases),
    }
    return {
        "schema_version": 1,
        "generator": "scripts/reference/materials/smiles_chembl_1k.py",
        "source": "sci-form data/chembl_1k_practical.smi (same maintainer)",
        "tool_versions": common.versions("rdkit"),
        "tolerances": TOLERANCES,
        "summary": summary,
        "cases": cases,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    document = campaign()
    if arguments.check:
        current = json.loads(OUTPUT.read_text())
        if current != document:
            print(f"stale {OUTPUT}")
            return 1
        print(f"ok {OUTPUT}")
        return 0
    OUTPUT.write_text(json.dumps(document, indent=1) + "\n")
    print(f"wrote {OUTPUT} ({document['summary']['total']} cases)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
