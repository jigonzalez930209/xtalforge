"""RDKit hydrogen references for xtalforge (Task 24.7.7)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MOLECULES = [
    ("methane", "C", False, False),
    ("water", "O", False, False),
    ("ammonia", "N", False, False),
    ("methanol", "CO", False, False),
    ("ethane", "CC", False, False),
    ("propane", "CCC", False, False),
    ("cyclohexane", "C1CCCCC1", False, False),
    ("benzene", "c1ccccc1", True, False),
    ("pyridine", "c1ccncc1", True, False),
    ("naphthalene", "c1ccc2ccccc2c1", True, False),
    ("benzoic-acid", "O=C(O)c1ccccc1", False, False),
    ("ethene", "C=C", False, False),
    ("acetylene", "C#C", False, False),
    ("acetate", "CC(=O)[O-]", False, False),
    ("tetramethylammonium", "C[N+](C)(C)C", False, False),
]
TOLERANCES = {
    "count_exact": 0.0,
    "bond_angstrom": 0.05,
    "angle_degree": 5.0,
    "position_angstrom": 0.05,
}


def case(name: str, smiles: str, planar: bool, limited: bool) -> dict:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(molecule, randomSeed=7) != 0:
        raise SystemExit(f"{name}: embedding failed")
    AllChem.MMFFOptimizeMolecule(molecule)
    heavy = Chem.RemoveHs(molecule)
    conformer = molecule.GetConformer()
    heavy_conformer = heavy.GetConformer()
    hydrogen_positions = []
    for atom in molecule.GetAtoms():
        if atom.GetSymbol() != "H":
            continue
        point = conformer.GetAtomPosition(atom.GetIdx())
        hydrogen_positions.append([point.x, point.y, point.z])
    heavy_positions = []
    for atom in heavy.GetAtoms():
        point = heavy_conformer.GetAtomPosition(atom.GetIdx())
        heavy_positions.append([point.x, point.y, point.z])
    return {
        "name": name,
        "smiles": smiles,
        "planar": planar,
        "limited": limited,
        "heavy_count": heavy.GetNumAtoms(),
        "hydrogen_count": len(hydrogen_positions),
        "sdf": Chem.MolToMolBlock(heavy),
        "heavy_positions": heavy_positions,
        "hydrogen_positions": hydrogen_positions,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/hydrogens_rdkit.py",
        command="python scripts/reference/materials/hydrogens_rdkit.py",
        inputs=[],
        tool_versions=common.versions("rdkit"),
        tolerances=TOLERANCES,
        cases=[case(*item) for item in MOLECULES],
    )
    return common.finish("materials", "hydrogens_rdkit", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
