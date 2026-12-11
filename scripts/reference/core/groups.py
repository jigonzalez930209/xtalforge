"""Functional-group atom sets from RDKit SMARTS (Task 24.2.8).

The molecule fixtures keep their atom order, so the SMARTS matches and the
xtalforge group indices refer to the same atoms.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MOLECULES = ["ammonia", "bdc", "btc", "chfclbr", "ethane", "benzene"]
TOLERANCES = {"group_atom_set_differences": 0.5}


def matches(path: Path) -> list[dict]:
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    molecule = Chem.MolFromXYZFile(str(path))
    if molecule is None:
        raise RuntimeError(f"RDKit cannot read {path}")
    rdDetermineBonds.DetermineBonds(molecule, charge=0)
    groups = []
    queries = {
        "hydroxyl": Chem.MolFromSmarts("[O;H1,H2]"),
        "amine": Chem.MolFromSmarts("[NX3]"),
        "carboxylate": Chem.MolFromSmarts("[#6](~[#8])~[#8]"),
        "fluoride": Chem.MolFromSmarts("[F][C]"),
    }
    for kind, query in queries.items():
        for match in molecule.GetSubstructMatches(query):
            atoms = set(int(atom) for atom in match)
            if kind == "hydroxyl":
                oxygen = next(iter(atoms))
                atoms.update(
                    neighbour.GetIdx()
                    for neighbour in molecule.GetAtomWithIdx(oxygen).GetNeighbors()
                    if neighbour.GetSymbol() == "H"
                )
            elif kind == "carboxylate":
                carbon = next(iter(atoms))
                atoms.update(
                    neighbour.GetIdx()
                    for neighbour in molecule.GetAtomWithIdx(carbon).GetNeighbors()
                    if neighbour.GetSymbol() == "O"
                )
            groups.append({"kind": kind, "atoms": sorted(atoms)})
    return sorted(groups, key=lambda group: (group["kind"], group["atoms"]))


def build() -> tuple[list[dict], list[Path]]:
    cases = []
    inputs = []
    for name in MOLECULES:
        path = common.ROOT / "tests" / "materials" / "molecules" / f"{name}.xyz"
        inputs.append(path)
        cases.append(
            {
                "name": name,
                "file": path.relative_to(common.ROOT).as_posix(),
                "groups": matches(path),
            }
        )
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/core/groups.py",
        command="python scripts/reference/core/groups.py",
        inputs=inputs,
        tool_versions=common.versions("rdkit"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "groups", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
