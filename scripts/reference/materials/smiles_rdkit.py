"""SMILES graphs from RDKit for xtalforge (Task 24.11.1)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SMILES = [
    "C",
    "CC",
    "CCO",
    "C=C",
    "C#C",
    "C1CCCCC1",
    "c1ccccc1",
    "c1ccncc1",
    "c1ccc2ccccc2c1",
    "CC(=O)[O-]",
    "C[N+](C)(C)C",
    "[NH4+]",
    "O=C(O)c1ccccc1",
    "ClCCl",
    "BrCBr",
    "IC",
    "N#N",
    "CC(C)C",
    "CCOC(=O)C",
    "c1ccc(cc1)C(=O)O",
    "O=C([O-])c1ccccc1",
    "C1CC2CCC1CC2",
]
TOLERANCES = {"atoms_exact": 0.0, "bonds_exact": 0.0}


def case(smiles: str) -> dict:
    from rdkit import Chem

    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        raise SystemExit(f"RDKit could not parse {smiles}")
    atoms = [
        {
            "element": atom.GetSymbol(),
            "charge": int(atom.GetFormalCharge()),
            "aromatic": bool(atom.GetIsAromatic()),
        }
        for atom in molecule.GetAtoms()
    ]
    bonds = []
    for bond in molecule.GetBonds():
        order = 1.5 if bond.GetBondType() == Chem.BondType.AROMATIC else bond.GetBondTypeAsDouble()
        bonds.append(
            {
                "a": int(bond.GetBeginAtomIdx()),
                "b": int(bond.GetEndAtomIdx()),
                "order": float(order),
            }
        )
    bonds.sort(key=lambda bond: (min(bond["a"], bond["b"]), max(bond["a"], bond["b"]), bond["order"]))
    degrees = [0] * len(atoms)
    for bond in bonds:
        degrees[bond["a"]] += 1
        degrees[bond["b"]] += 1
    return {
        "smiles": smiles,
        "canonical": Chem.MolToSmiles(molecule),
        "roundtrip": all(degree <= 2 for degree in degrees),
        "atoms": atoms,
        "bonds": bonds,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/smiles_rdkit.py",
        command="python scripts/reference/materials/smiles_rdkit.py",
        inputs=[],
        tool_versions=common.versions("rdkit"),
        tolerances=TOLERANCES,
        cases=[case(smiles) for smiles in SMILES],
    )
    return common.finish("materials", "smiles_rdkit", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
