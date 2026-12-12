"""ASE, pymatgen, phonopy and RDKit adapter round trips (Task 24.12.4)."""

from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
from xtalforge import adapters
ase = pytest.importorskip("ase")
pymatgen = pytest.importorskip("pymatgen")
phonopy = pytest.importorskip("phonopy")
rdkit = pytest.importorskip("rdkit")

import numpy as np
from ase import Atoms
from ase.constraints import FixAtoms
from phonopy.structure.atoms import PhonopyAtoms
from pymatgen.core import Lattice, Molecule, Structure


def test_ase_round_trip() -> None:
    atoms = Atoms(
        "NaCl",
        positions=[[0.0, 0.0, 0.0], [2.82, 2.82, 2.82]],
        cell=[[5.64, 0.0, 0.0], [0.0, 5.64, 0.0], [0.0, 0.0, 5.64]],
        pbc=[True, True, False],
    )
    atoms.set_initial_charges([1.0, -1.0])
    atoms.set_initial_magnetic_moments([0.0, 0.5])
    atoms.set_tags([1, 2])
    atoms.set_array("labels", np.array(["NaA", "ClB"]))
    atoms.info["source"] = "round-trip"
    atoms.set_constraint(FixAtoms(indices=[0]))
    document = adapters.ase_to_structure_json(atoms)
    back = adapters.structure_to_ase(document)
    assert back.get_chemical_symbols() == ["Na", "Cl"]
    assert np.allclose(back.cell[:], atoms.cell[:], atol=1e-12)
    assert np.allclose(back.get_positions(), atoms.get_positions(), atol=1e-12)
    assert list(back.pbc) == [True, True, False]
    assert np.allclose(back.get_initial_charges(), [1.0, -1.0])
    assert np.allclose(back.get_initial_magnetic_moments(), [0.0, 0.5])
    assert list(back.get_tags()) == [1, 2]
    assert list(back.arrays["labels"]) == ["NaA", "ClB"]
    assert back.info["source"] == "round-trip"
    assert len(back.constraints) == 1
    assert list(back.constraints[0].get_indices()) == [0]


def test_pymatgen_round_trip() -> None:
    lattice = Lattice.cubic(5.64)
    structure = Structure(
        lattice,
        ["Na", "Cl"],
        [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        site_properties={
            "xtalforge_tag": [1, 2],
            "xtalforge_magnetic_moment": [0.0, 0.5],
        },
        validate_proximity=False,
    )
    document = adapters.pymatgen_to_structure_json(structure)
    back = adapters.structure_to_pymatgen(document)
    assert [site.species_string for site in back.sites] == ["Na", "Cl"]
    assert np.allclose(back.lattice.matrix, structure.lattice.matrix, atol=1e-12)
    assert np.allclose(back.frac_coords, structure.frac_coords, atol=1e-12)
    assert list(back.site_properties["xtalforge_tag"]) == [1, 2]
    assert np.allclose(back.site_properties["xtalforge_magnetic_moment"], [0.0, 0.5])
    molecule = Molecule(["C", "O"], [[0.0, 0.0, 0.0], [1.2, 0.0, 0.0]])
    document = adapters.pymatgen_to_structure_json(molecule)
    back = adapters.structure_to_pymatgen(document)
    assert isinstance(back, Molecule)
    assert np.allclose(back.cart_coords, molecule.cart_coords, atol=1e-12)


def test_phonopy_adapter_preserves_cell_and_positions() -> None:
    atoms = Atoms(
        "NaCl",
        positions=[[0.0, 0.0, 0.0], [2.82, 2.82, 2.82]],
        cell=[[5.64, 0.0, 0.0], [0.0, 5.64, 0.0], [0.0, 0.0, 5.64]],
        pbc=True,
    )
    document = adapters.ase_to_structure_json(atoms)
    phonon = adapters.structure_to_phonopy_atoms(document)
    assert isinstance(phonon, PhonopyAtoms)
    assert phonon.symbols == ["Na", "Cl"]
    assert np.allclose(phonon.cell, atoms.cell[:], atol=1e-12)
    assert np.allclose(phonon.scaled_positions, atoms.get_scaled_positions(), atol=1e-12)


def test_rdkit_round_trip() -> None:
    from rdkit import Chem
    from rdkit.Chem import AllChem

    molecule = Chem.AddHs(Chem.MolFromSmiles("c1ccccc1"))
    AllChem.EmbedMolecule(molecule, randomSeed=7)
    document = adapters.rdkit_to_structure_json(molecule)
    back = adapters.structure_to_rdkit(document)
    assert back.GetNumAtoms() == molecule.GetNumAtoms()
    assert [atom.GetSymbol() for atom in back.GetAtoms()] == [
        atom.GetSymbol() for atom in molecule.GetAtoms()
    ]
    assert back.GetNumBonds() == molecule.GetNumBonds()
    first = molecule.GetConformer()
    second = back.GetConformer()
    for index in range(molecule.GetNumAtoms()):
        assert second.GetAtomPosition(index).x == pytest.approx(
            first.GetAtomPosition(index).x, abs=1e-9
        )
        assert second.GetAtomPosition(index).y == pytest.approx(
            first.GetAtomPosition(index).y, abs=1e-9
        )
        assert second.GetAtomPosition(index).z == pytest.approx(
            first.GetAtomPosition(index).z, abs=1e-9
        )
    for bond in molecule.GetBonds():
        rebuilt = back.GetBondBetweenAtoms(
            bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        )
        assert rebuilt is not None
        assert rebuilt.GetBondTypeAsDouble() == bond.GetBondTypeAsDouble()


ROOT = Path(__file__).parents[3]
CORPUS = sorted((ROOT / "tests" / "corpus").rglob("*.cif"))
ASE_SKIP = {"edge/malformed.cif"}
PYMATGEN_SKIP = {"edge/malformed.cif"}


def _relative(path: Path) -> str:
    return path.relative_to(ROOT / "tests" / "corpus").as_posix()


def _compare(original: dict, rebuilt: dict, path: Path) -> None:
    assert len(rebuilt["sites"]) == len(original["sites"]), path
    assert [site["element"] for site in rebuilt["sites"]] == [
        site["element"] for site in original["sites"]
    ], path
    assert np.allclose(original["lattice"], rebuilt["lattice"], atol=1e-9), path
    first = np.array([site["frac"] for site in original["sites"]])
    second = np.array([site["frac"] for site in rebuilt["sites"]])
    delta = second - first
    delta -= np.round(delta)
    assert np.max(np.abs(delta)) <= 1e-9, path
    assert np.allclose(
        [site["occupancy"] for site in original["sites"]],
        [site["occupancy"] for site in rebuilt["sites"]],
        atol=1e-9,
    ), path


def test_ase_round_trip_on_the_corpus() -> None:
    compared = 0
    for path in CORPUS:
        if _relative(path) in ASE_SKIP:
            continue
        payload = xtalforge.read_structure(path.read_text(encoding="utf-8"), "cif")
        original = __import__("json").loads(payload["json"])["structure"]
        atoms = adapters.structure_to_ase(payload["json"])
        rebuilt = __import__("json").loads(
            adapters.ase_to_structure_json(atoms)
        )["structure"]
        _compare(original, rebuilt, path)
        compared += 1
    assert compared == len(CORPUS) - len(ASE_SKIP)
    assert any(
        site["element"] == "D"
        for path in CORPUS
        if _relative(path) == "cod/MIL-53.cif"
        for site in __import__("json").loads(
            xtalforge.read_structure(path.read_text(encoding="utf-8"), "cif")["json"]
        )["structure"]["sites"]
    )


def test_pymatgen_round_trip_on_the_corpus() -> None:
    compared = 0
    for path in CORPUS:
        if _relative(path) in PYMATGEN_SKIP:
            continue
        payload = xtalforge.read_structure(path.read_text(encoding="utf-8"), "cif")
        original = __import__("json").loads(payload["json"])["structure"]
        structure = adapters.structure_to_pymatgen(payload["json"])
        rebuilt = __import__("json").loads(
            adapters.pymatgen_to_structure_json(structure)
        )["structure"]
        _compare(original, rebuilt, path)
        compared += 1
    assert compared == len(CORPUS) - len(PYMATGEN_SKIP)
