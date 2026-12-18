"""OpenSMILES conformance cases (Task 24.11.13)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

OUTPUT = common.ROOT / "tests/reference/materials/opensmiles.json"
VALID = [
    "C",
    "CC",
    "C=C",
    "C#C",
    "CCO",
    "c1ccccc1",
    "c1ccncc1",
    "c1ccc2ccccc2c1",
    "[NH4+]",
    "[O-]",
    "[13C]",
    "[2H]O[2H]",
    "F/C=C/F",
    "F/C=C\\F",
    "N[C@@H](C)C(=O)O",
    "N[C@H](C)C(=O)O",
    "C1CCCCC1",
    "C%10CC%10",
    "C.C",
    "[Na+].[Cl-]",
    "c1ccc2[nH]ccc2c1",
    "O=C(O)c1ccccc1",
    "C(C)(C)(C)C",
    "[C@@H](F)(Cl)Br",
    "C/C=C/C=C/C",
    "[nH]1cccc1",
    "C1=CC=CC=C1",
    "[O-][N+](=O)O",
    "[Cu+2]",
    "[Fe]",
    "C%11CC%11",
    "C1CC2CCC1CC2",
    "C12C3C4C1C5C2C3C45",
    "O=S(=O)(O)O",
    "P(=O)(O)(O)O",
    "[Si](C)(C)(C)C",
    "[B-](F)(F)(F)F",
    "c1ccc(cc1)C#N",
    "C1=CC2=CC=CC=C2C=C1",
]
INVALID = ["C(", "C1CC", "C%1", "[Zz]", "C..C", "[C", "C==C"]


def document() -> dict:
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    cases = []
    for smiles in VALID:
        molecule = Chem.MolFromSmiles(smiles)
        if molecule is None:
            raise SystemExit(f"RDKit rejects valid case {smiles!r}")
        cases.append(
            {
                "smiles": smiles,
                "valid": True,
                "canonical": Chem.MolToSmiles(molecule),
            }
        )
    for smiles in INVALID:
        if Chem.MolFromSmiles(smiles) is not None:
            raise SystemExit(f"RDKit accepts invalid case {smiles!r}")
        cases.append({"smiles": smiles, "valid": False, "canonical": None})
    return {
        "schema_version": 1,
        "generator": "scripts/reference/materials/opensmiles.py",
        "source": "OpenSMILES 1.0 grammar and examples",
        "tool_versions": common.versions("rdkit"),
        "cases": cases,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    document_data = document()
    if arguments.check:
        if json.loads(OUTPUT.read_text()) != document_data:
            print(f"stale {OUTPUT}")
            return 1
        print(f"ok {OUTPUT}")
        return 0
    OUTPUT.write_text(json.dumps(document_data, indent=1) + "\n")
    print(f"wrote {OUTPUT} ({len(document_data['cases'])} cases)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
