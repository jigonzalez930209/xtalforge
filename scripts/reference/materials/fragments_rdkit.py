"""Fragment library composition from RDKit (Task 24.11.2)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

LIBRARY = Path(__file__).resolve().parents[3] / "crates/xtalforge-build/data/fragments.json"
TOLERANCES = {"atom_count_exact": 0.0, "minimum_distance_angstrom": 0.4}


def case(fragment: dict) -> dict:
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    molecule = Chem.MolFromSmiles(fragment["smiles"])
    if molecule is None:
        raise SystemExit(f"RDKit could not sanitize {fragment['name']!r}")
    counts: dict[str, int] = {}
    for atom in molecule.GetAtoms():
        symbol = "X" if atom.GetSymbol() == "*" else atom.GetSymbol()
        counts[symbol] = counts.get(symbol, 0) + 1
    return {
        "name": fragment["name"],
        "smiles": fragment["smiles"],
        "category": fragment["category"],
        "formula": rdMolDescriptors.CalcMolFormula(molecule),
        "atom_counts": counts,
        "bond_count": molecule.GetNumBonds(),
        "canonical_smiles": Chem.MolToSmiles(molecule),
        "sanitized": True,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    library = json.loads(LIBRARY.read_text())["fragments"]
    document = common.envelope(
        generator="scripts/reference/materials/fragments_rdkit.py",
        command="python scripts/reference/materials/fragments_rdkit.py",
        inputs=["crates/xtalforge-build/data/fragments.json"],
        tool_versions=common.versions("rdkit"),
        tolerances=TOLERANCES,
        cases=[case(fragment) for fragment in library],
    )
    return common.finish("materials", "fragments_rdkit", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
