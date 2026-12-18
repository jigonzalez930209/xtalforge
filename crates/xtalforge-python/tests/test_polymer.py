"""Polymer density, composition and RDKit chain bonding (Task 24.11.4)."""

import math

import pytest

xtalforge = pytest.importorskip("xtalforge")
Chem = pytest.importorskip("rdkit.Chem")

CASES = [("CC", 10, 1.0), ("C=C", 10, 1.0), ("CCO", 10, 0.98)]


def _minimum_image(frac: list[list[float]], lattice: list[list[float]]) -> list[float]:
    values = []
    for first in range(len(frac)):
        for second in range(first + 1, len(frac)):
            delta = [frac[second][axis] - frac[first][axis] for axis in range(3)]
            delta = [value - round(value) for value in delta]
            cart = [
                sum(delta[k] * lattice[k][axis] for k in range(3))
                for axis in range(3)
            ]
            values.append(math.sqrt(sum(value * value for value in cart)))
    return values


def _chain_molecule(smiles: str, monomers: int) -> object:
    unit = Chem.MolFromSmiles(smiles)
    atoms = [atom.GetSymbol() for atom in unit.GetAtoms()]
    edges = [
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx(), bond.GetBondType())
        for bond in unit.GetBonds()
    ]
    size = len(atoms)
    molecule = Chem.RWMol()
    for _ in range(monomers):
        for symbol in atoms:
            molecule.AddAtom(Chem.Atom(symbol))
    for copy in range(monomers):
        offset = copy * size
        for begin, end, order in edges:
            molecule.AddBond(offset + begin, offset + end, order)
        molecule.AddBond(offset + size - 1, ((copy + 1) % monomers) * size, Chem.BondType.SINGLE)
    Chem.SanitizeMol(molecule)
    return molecule


def test_polymer_density_composition_and_rdkit_bonding() -> None:
    for smiles, monomers, target in CASES:
        build = xtalforge.build_polymer(smiles, monomers, target)
        assert build["n_sites"] == len(Chem.MolFromSmiles(smiles).GetAtoms()) * monomers
        assert build["density"] == pytest.approx(target, rel=0.01)
        lattice = build["lattice"]["matrix"]
        frac = [site["frac"] for site in build["sites"]]
        distances = _minimum_image(frac, lattice)
        assert min(distances) >= 1.0
        molecule = _chain_molecule(smiles, monomers)
        assert molecule.GetNumAtoms() == build["n_sites"]
        assert Chem.MolToSmiles(molecule)
    widened = xtalforge.build_polymer("CCO", 10, 1.0)
    assert widened["density"] < 1.0
    assert any("widened" in step for step in widened["steps"])
