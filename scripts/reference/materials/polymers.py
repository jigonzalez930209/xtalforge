"""Polymer density, composition, clashes and RDKit bonding (Task 24.11.4)."""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CASES = [("CC", 10, 1.0), ("C=C", 10, 1.0), ("CCO", 10, 0.98)]
CUTOFF = 1.8
TOLERANCES = {
    "density_relative": 1e-6,
    "distance_angstrom": 1e-9,
    "atom_count_exact": 0.0,
}


def pair_distances(frac: np.ndarray, lattice: np.ndarray) -> np.ndarray:
    count = len(frac)
    values = []
    for first in range(count):
        for second in range(first + 1, count):
            delta = frac[second] - frac[first]
            delta -= np.round(delta)
            values.append(float(np.linalg.norm(delta @ lattice)))
    return np.array(values)


def rdkit_check(smiles: str, monomers: int) -> tuple[bool, str]:
    from rdkit import Chem

    unit = Chem.MolFromSmiles(smiles)
    if unit is None:
        return False, ""
    atoms = [atom.GetSymbol() for atom in unit.GetAtoms()]
    edges = [
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetBondTypeAsDouble())
        for bond in unit.GetBonds()
    ]
    size = len(atoms)
    molecule = Chem.RWMol()
    for _ in range(monomers):
        for symbol in atoms:
            molecule.AddAtom(Chem.Atom(symbol))
    bond_types = {
        1.0: Chem.BondType.SINGLE,
        1.5: Chem.BondType.AROMATIC,
        2.0: Chem.BondType.DOUBLE,
        3.0: Chem.BondType.TRIPLE,
    }
    for copy in range(monomers):
        offset = copy * size
        for begin, end, order in edges:
            molecule.AddBond(offset + begin, offset + end, bond_types[order])
        tail = offset + size - 1
        head = ((copy + 1) % monomers) * size
        molecule.AddBond(tail, head, Chem.BondType.SINGLE)
    try:
        Chem.SanitizeMol(molecule)
    except Exception:
        return False, ""
    return True, Chem.MolToSmiles(molecule)


def case(smiles: str, monomers: int, density: float) -> dict:
    import xtalforge

    build = xtalforge.build_polymer(smiles, monomers, density)
    structure = build
    lattice = np.array(structure["lattice"]["matrix"])
    frac = np.array([site["frac"] for site in structure["sites"]])
    values = pair_distances(frac, lattice)
    bonds = values[values < CUTOFF]
    counts: dict[str, int] = {}
    for site in structure["sites"]:
        counts[site["element"]] = counts.get(site["element"], 0) + 1
    valid, canonical = rdkit_check(smiles, monomers)
    return {
        "smiles": smiles,
        "monomers": monomers,
        "target_density": density,
        "atoms": len(frac),
        "elements": counts,
        "density": float(structure["density"]),
        "min_pair_distance": float(values.min()),
        "min_nonbond_distance": float(values[values >= CUTOFF].min()),
        "bond_count": int(len(bonds)),
        "mean_bond": float(bonds.mean()),
        "rdkit_valid": valid,
        "rdkit_smiles": canonical,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/polymers.py",
        command="python scripts/reference/materials/polymers.py",
        inputs=[],
        tool_versions=common.versions("rdkit", "xtalforge"),
        tolerances=TOLERANCES,
        cases=[case(smiles, monomers, density) for smiles, monomers, density in CASES],
    )
    return common.finish("materials", "polymers", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
