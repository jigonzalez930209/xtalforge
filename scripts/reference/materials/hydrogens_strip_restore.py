"""Hydrogen strip-restore references for periodic MOFs and molecular crystals (Task 24.7.16)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MOFS = [
    "tests/corpus/prepared/MOF-5.cif",
    "tests/corpus/prepared/HKUST-1.cif",
    "tests/corpus/prepared/MOF-74.cif",
]
MOLECULES = [
    ("benzene", "c1ccccc1"),
    ("naphthalene", "c1ccc2ccccc2c1"),
    ("benzoquinone", "O=C1C=CC(=O)C=C1"),
]
TOLERANCES = {
    "count_exact": 0.0,
    "position_angstrom": 0.1,
    "bond_angstrom": 0.05,
}


def mof_case(path: str) -> dict:
    from pymatgen.core import Structure

    structure = Structure.from_file(common.ROOT / path)
    symbols = [str(site.specie) for site in structure]
    return {
        "name": Path(path).stem,
        "kind": "mof",
        "file": path,
        "heavy_count": sum(1 for symbol in symbols if symbol != "H"),
        "hydrogen_count": sum(1 for symbol in symbols if symbol == "H"),
    }


def molecule_case(name: str, smiles: str) -> dict:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    molecule = Chem.AddHs(Chem.MolFromSmiles(smiles))
    if AllChem.EmbedMolecule(molecule, randomSeed=7) != 0:
        raise SystemExit(f"{name}: embedding failed")
    AllChem.MMFFOptimizeMolecule(molecule)
    hydrogen_count = sum(1 for atom in molecule.GetAtoms() if atom.GetSymbol() == "H")
    return {
        "name": name,
        "kind": "molecule",
        "smiles": smiles,
        "heavy_count": molecule.GetNumAtoms() - hydrogen_count,
        "hydrogen_count": hydrogen_count,
        "sdf": Chem.MolToMolBlock(molecule),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [mof_case(path) for path in MOFS]
    cases.extend(molecule_case(*item) for item in MOLECULES)
    document = common.envelope(
        generator="scripts/reference/materials/hydrogens_strip_restore.py",
        command="python scripts/reference/materials/hydrogens_strip_restore.py",
        inputs=MOFS,
        tool_versions=common.versions("pymatgen", "rdkit"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "hydrogens_strip_restore", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
