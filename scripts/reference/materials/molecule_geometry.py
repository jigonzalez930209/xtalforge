"""Embedded molecule geometries from RDKit (Task 24.11.8)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SMILES = [
    "CCO",
    "c1ccccc1",
    "c1ccncc1",
    "CC(C)C",
    "C1CCCCC1",
    "C=C",
    "CCC",
    "CCCC",
    "CO",
    "C1CC2CCC1CC2",
    "C#C",
]
TOLERANCES = {"bond_angstrom": 0.05, "angle_degree": 5.0}


def case(smiles: str) -> dict:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(molecule, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(molecule)
    heavy = Chem.RemoveHs(molecule)
    conformer = heavy.GetConformer()
    positions = [
        [
            conformer.GetAtomPosition(atom.GetIdx()).x,
            conformer.GetAtomPosition(atom.GetIdx()).y,
            conformer.GetAtomPosition(atom.GetIdx()).z,
        ]
        for atom in heavy.GetAtoms()
    ]
    bonds = [
        [bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()] for bond in heavy.GetBonds()
    ]
    return {
        "smiles": smiles,
        "elements": [atom.GetSymbol() for atom in heavy.GetAtoms()],
        "positions": positions,
        "bonds": bonds,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/molecule_geometry.py",
        command="python scripts/reference/materials/molecule_geometry.py",
        inputs=[],
        tool_versions=common.versions("rdkit"),
        tolerances=TOLERANCES,
        cases=[case(smiles) for smiles in SMILES],
    )
    return common.finish("materials", "molecule_geometry", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
