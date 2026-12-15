"""Cross-tool format round trips and conversions (Task 24.2.4)."""

from __future__ import annotations

import io
import json
import shutil
import subprocess
import sys
import warnings
from pathlib import Path

import numpy as np
import pytest

xtalforge = pytest.importorskip("xtalforge")
ase = pytest.importorskip("ase")
pymatgen = pytest.importorskip("pymatgen")
gemmi = pytest.importorskip("gemmi")
rdkit = pytest.importorskip("rdkit")

from ase import Atoms
from ase.io import read as ase_read, write as ase_write
from gemmi import cif as gemmi_cif
from pymatgen.core import Lattice as PmgLattice, Structure as PmgStructure
from pymatgen.io.cif import CifParser, CifWriter
from pymatgen.io.cssr import Cssr
from pymatgen.io.res import ResIO
from pymatgen.io.vasp import Poscar
from pymatgen.io.xyz import XYZ
from rdkit import Chem
from rdkit.Chem import AllChem

ROOT = Path(__file__).resolve().parents[3]
FIXTURE = ROOT / "tests" / "reference" / "core" / "formats.json"
LATTICE = np.array([[5.62, 0.0, 0.0], [0.0, 5.62, 0.0], [0.0, 0.0, 5.62]])
FRACS = np.array(
    [
        [0.0, 0.0, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
        [0.5, 0.5, 0.5],
        [0.5, 0.0, 0.0],
        [0.0, 0.5, 0.0],
        [0.0, 0.0, 0.5],
    ]
)
ELEMENTS = ["Na"] * 4 + ["Cl"] * 4
CART = FRACS @ LATTICE


def p1_nacl() -> xtalforge.Structure:
    return xtalforge.Structure.from_arrays(
        LATTICE.tolist(),
        [11] * 4 + [17] * 4,
        FRACS.tolist(),
    )


def periodic_error(actual: xtalforge.Structure) -> float:
    cell = np.asarray(actual.cell)
    assert np.allclose(cell, LATTICE, atol=1e-4), cell
    doc = json.loads(actual.to_json())["structure"]
    p1 = actual.p1()
    used = [False] * len(ELEMENTS)
    worst = 0.0
    for element, frac in zip(ELEMENTS, FRACS):
        candidates = [
            (index, np.array(point))
            for index, point in enumerate(p1.frac)
            if not used[index] and actual.p1().elements[index] == element
        ]
        assert candidates
        best = None
        for index, point in candidates:
            delta = point - frac
            delta -= np.round(delta)
            distance = np.max(np.abs(delta @ LATTICE))
            if best is None or distance < best[1]:
                best = (index, distance)
        assert best is not None
        used[best[0]] = True
        worst = max(worst, float(best[1]))
    assert doc["n_sites"] == 8
    return worst


def assert_periodic(cell, elements, fracs, tolerance: float = 1e-4) -> None:
    assert np.allclose(np.asarray(cell), LATTICE, atol=tolerance)
    assert sorted(elements) == sorted(ELEMENTS)
    actual_fracs = np.asarray(fracs)
    for element, frac in zip(ELEMENTS, FRACS):
        distances = []
        for other, point in zip(elements, actual_fracs):
            if other != element:
                continue
            delta = point - frac
            delta -= np.round(delta)
            distances.append(np.max(np.abs(delta @ LATTICE)))
        assert distances and min(distances) <= tolerance


def assert_cart(elements, positions, tolerance: float = 1e-3) -> None:
    assert sorted(elements) == sorted(ELEMENTS)
    positions = np.asarray(positions)
    for element, expected in zip(ELEMENTS, CART):
        candidates = [
            np.linalg.norm(point - expected)
            for other, point in zip(elements, positions)
            if other == element
        ]
        assert candidates and min(candidates) <= tolerance


def gemmi_atoms(structure) -> tuple[list[str], list[list[float]]]:
    elements = []
    positions = []
    for model in structure:
        for chain in model:
            for residue in chain:
                for atom in residue:
                    elements.append(atom.element.name)
                    positions.append([atom.pos.x, atom.pos.y, atom.pos.z])
    return elements, positions


def obabel_path() -> str | None:
    sibling = Path(sys.executable).parent / "obabel"
    if sibling.is_file():
        return str(sibling)
    return shutil.which("obabel")


def test_xtalforge_writes_are_read_by_reference_tools(tmp_path: Path) -> None:
    structure = p1_nacl()
    cif = structure.to_format("cif")
    import iotbx

    dictionary = Path(iotbx.__file__).parent / "cif" / "dictionaries" / "cif_core.dic.gz"
    messages: list[str] = []
    ddl = gemmi_cif.Ddl(messages.append)
    ddl.read_ddl(gemmi_cif.read(str(dictionary)))
    assert ddl.validate_cif(gemmi_cif.read_string(cif))
    assert messages == []

    extensions = {
        "cif": "cif",
        "mcif": "mcif",
        "poscar": "vasp",
        "xyz": "xyz",
        "extxyz": "extxyz",
        "pmg-json": "json",
        "cssr": "cssr",
        "gen": "gen",
        "lammps-data": "data",
        "shelx": "res",
        "pdb": "pdb",
        "sdf": "sdf",
    }
    texts: dict[str, str] = {}
    document_text = structure.to_json()
    for format_name, extension in extensions.items():
        text = structure.to_format(format_name)
        texts[format_name] = text
        path = tmp_path / f"written.{extension}"
        result = xtalforge.write(str(path), document_text)
        assert result["bytes"] > 0
        assert path.read_text(encoding="utf-8") == text

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parsed = CifParser.from_str(texts["cif"]).parse_structures(primitive=False)[0]
        assert_periodic(
            parsed.lattice.matrix,
            [site.specie.symbol for site in parsed],
            parsed.frac_coords,
        )
        poscar = Poscar.from_str(texts["poscar"]).structure
        assert_periodic(
            poscar.lattice.matrix,
            [site.specie.symbol for site in poscar],
            poscar.frac_coords,
        )
        cssr = Cssr.from_str(texts["cssr"]).structure
        assert_periodic(
            cssr.lattice.matrix,
            [site.specie.symbol for site in cssr],
            cssr.frac_coords,
        )
        json_structure = PmgStructure.from_dict(json.loads(texts["pmg-json"]))
        assert_periodic(
            json_structure.lattice.matrix,
            [site.specie.symbol for site in json_structure],
            json_structure.frac_coords,
            tolerance=1e-9,
        )
        shelx = ResIO.structure_from_str(texts["shelx"])
        assert_periodic(
            shelx.lattice.matrix,
            [site.specie.symbol for site in shelx],
            shelx.frac_coords,
            tolerance=1e-5,
        )

    xyz_molecule = XYZ.from_str(texts["xyz"]).all_molecules[0]
    assert_cart(
        [str(site.specie) for site in xyz_molecule.sites],
        xyz_molecule.cart_coords,
        tolerance=1e-5,
    )
    extxyz_atoms = ase_read(io.StringIO(texts["extxyz"]), format="extxyz")
    assert_periodic(
        extxyz_atoms.cell.array,
        extxyz_atoms.get_chemical_symbols(),
        extxyz_atoms.get_scaled_positions(),
        tolerance=1e-5,
    )

    gemmi_cif_doc = gemmi_cif.read_string(texts["cif"])
    gemmi_small = gemmi.make_small_structure_from_block(gemmi_cif_doc.sole_block())
    gemmi_sites = gemmi_small.get_all_unit_cell_sites()
    gemmi_cell = gemmi_small.cell
    gemmi_matrix = PmgLattice.from_parameters(
        gemmi_cell.a,
        gemmi_cell.b,
        gemmi_cell.c,
        gemmi_cell.alpha,
        gemmi_cell.beta,
        gemmi_cell.gamma,
    ).matrix
    assert_periodic(
        gemmi_matrix,
        [site.element.name for site in gemmi_sites],
        [[site.fract.x, site.fract.y, site.fract.z] for site in gemmi_sites],
        tolerance=5e-4,
    )
    gemmi_mcif = gemmi.make_small_structure_from_block(
        gemmi_cif.read_string(texts["mcif"]).sole_block()
    )
    assert len(gemmi_mcif.get_all_unit_cell_sites()) == 8

    magndata = (ROOT / "tests" / "external" / "magndata" / "0.1000.mcif").read_text(
        encoding="utf-8"
    )
    magnetic = xtalforge.Structure(magndata, "mcif")
    magnetic_text = magnetic.to_format("mcif")
    assert "_atom_site_moment_label" in magnetic_text
    gemmi_magnetic = gemmi.make_small_structure_from_block(
        gemmi_cif.read_string(magnetic_text).sole_block()
    )
    assert len(gemmi_magnetic.sites) == 9
    assert xtalforge.read_structure(magnetic_text, "mcif")["n_sites"] == 9

    for format_name, extension, ase_format in [
        ("cif", "cif", "cif"),
        ("poscar", "vasp", "vasp"),
        ("gen", "gen", "gen"),
        ("lammps-data", "data", "lammps-data"),
        ("shelx", "res", "res"),
        ("pdb", "pdb", "proteindatabank"),
    ]:
        path = tmp_path / f"written.{extension}"
        atoms = ase_read(str(path), format=ase_format)
        assert_periodic(
            atoms.cell.array,
            atoms.get_chemical_symbols(),
            atoms.get_scaled_positions(),
            tolerance=1e-5,
        )

    pdb_path = tmp_path / "written.pdb"
    gemmi_structure = gemmi.read_structure(str(pdb_path))
    cell = gemmi_structure.cell
    assert abs(cell.a - 5.62) < 1e-3 and abs(cell.alpha - 90.0) < 1e-3
    elements, positions = gemmi_atoms(gemmi_structure)
    assert_cart(elements, positions, tolerance=2e-3)

    molecule = Chem.MolFromMolFile(str(tmp_path / "written.sdf"), sanitize=False, removeHs=False)
    assert molecule is not None and molecule.GetNumAtoms() == 8


def test_extxyz_columns_and_metadata_match_ase(tmp_path: Path) -> None:
    atoms = Atoms(
        ELEMENTS,
        positions=CART,
        cell=LATTICE,
        pbc=True,
    )
    forces = np.arange(24, dtype=float).reshape(8, 3) * 0.1
    charge = np.linspace(-1.0, 1.0, 8)
    atoms.set_array("forces", forces)
    atoms.set_array("charge", charge)
    atoms.info["energy"] = -12.5
    atoms.info["step"] = 4
    source = tmp_path / "ase.extxyz"
    ase_write(str(source), atoms, format="extxyz")
    text = source.read_text(encoding="utf-8")
    structure = xtalforge.Structure(text, "extxyz")
    document = json.loads(structure.to_json())["structure"]
    for index, site in enumerate(document["sites"]):
        assert site["props"]["forces"] == pytest.approx(forces[index].tolist(), abs=1e-6)
        assert site["props"]["charge"] == pytest.approx(charge[index], abs=1e-6)
    assert document["metadata"]["energy"] == "-12.5"
    assert document["metadata"]["step"] == "4"

    round_path = tmp_path / "round.extxyz"
    round_path.write_text(structure.to_format("extxyz"), encoding="utf-8")
    back = ase_read(str(round_path), format="extxyz")
    assert back.get_chemical_symbols() == ELEMENTS
    assert np.allclose(back.cell.array, LATTICE, atol=1e-6)
    assert np.allclose(back.get_positions(), CART, atol=1e-6)
    assert np.allclose(back.calc.results["forces"], forces, atol=1e-6)
    assert np.allclose(back.calc.results["charges"], charge, atol=1e-6)
    assert float(back.calc.results["energy"]) == pytest.approx(-12.5, abs=1e-6)
    assert int(back.info["step"]) == 4


def test_sdf_round_trip_with_rdkit() -> None:
    molecule = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(molecule, randomSeed=7)
    buffer = io.StringIO()
    writer = Chem.SDWriter(buffer)
    writer.write(molecule)
    writer.close()
    text = buffer.getvalue()
    structure = xtalforge.Structure(text, "sdf")
    assert structure.n_sites == molecule.GetNumAtoms()
    document = json.loads(structure.to_json())["structure"]
    expected_bonds = sorted(
        (
            min(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()),
            max(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()),
        )
        for bond in molecule.GetBonds()
    )
    actual_bonds = sorted(
        (min(bond["i"], bond["j"]), max(bond["i"], bond["j"]))
        for bond in document["explicit_bonds"]
    )
    assert actual_bonds == expected_bonds
    written = structure.to_format("sdf")
    rebuilt = Chem.MolFromMolBlock(written, sanitize=False, removeHs=False)
    assert rebuilt is not None
    assert rebuilt.GetNumAtoms() == molecule.GetNumAtoms()
    assert rebuilt.GetNumBonds() == molecule.GetNumBonds()
    conformer = rebuilt.GetConformer()
    positions = np.array(
        [
            list(conformer.GetAtomPosition(index))
            for index in range(rebuilt.GetNumAtoms())
        ]
    )
    assert np.allclose(positions, structure.positions, atol=1e-3)


def test_reference_tool_outputs_are_read_by_xtalforge(tmp_path: Path) -> None:
    structure = p1_nacl()
    atoms = Atoms(
        ELEMENTS,
        positions=CART,
        cell=LATTICE,
        pbc=True,
    )
    pmg = PmgStructure(
        PmgLattice(LATTICE),
        ELEMENTS,
        FRACS,
        coords_are_cartesian=False,
    )
    pymatgen_outputs = {
        "pmg.cif": str(CifWriter(pmg, symprec=None)),
        "pmg.vasp": str(Poscar(pmg)),
        "pmg.cssr": str(Cssr(pmg)),
        "pmg.res": ResIO.structure_to_str(pmg),
        "pmg.json": pmg.to_json(),
    }
    for name, content in pymatgen_outputs.items():
        path = tmp_path / name
        path.write_text(content, encoding="utf-8")
        summary = xtalforge.read(str(path))
        assert summary["n_sites"] == 8 and summary["formula"] == "Na4 Cl4"

    ase_path = tmp_path / "ase.pdb"
    ase_write(str(ase_path), atoms, format="proteindatabank")
    gemmi_structure = gemmi.read_structure(str(ase_path))
    mmcif_path = tmp_path / "gemmi.mmcif"
    mmcif_path.write_text(gemmi_structure.make_mmcif_document().as_string(), encoding="utf-8")
    pdb_path = tmp_path / "gemmi.pdb"
    gemmi_structure.write_minimal_pdb(str(pdb_path))
    for path in (mmcif_path, pdb_path):
        summary = xtalforge.read(str(path))
        assert summary["n_sites"] == 8 and summary["formula"] == "Na4 Cl4"

    ase_outputs = {
        "ase.cif": ("cif", {}),
        "ase.vasp": ("vasp", {}),
        "ase.xyz": ("xyz", {}),
        "ase.extxyz": ("extxyz", {}),
        "ase.gen": ("gen", {}),
        "ase.data": ("lammps-data", {"atom_style": "full", "masses": True}),
        "ase.res": ("res", {}),
        "ase.pdb": ("proteindatabank", {}),
    }
    for name, (format_name, kwargs) in ase_outputs.items():
        path = tmp_path / name
        ase_write(str(path), atoms, format=format_name, **kwargs)
        summary = xtalforge.read(str(path))
        assert summary["n_sites"] == 8 and summary["formula"] == "Na4 Cl4"

    ethanol = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(ethanol, randomSeed=7)
    sdf_path = tmp_path / "rdkit.sdf"
    writer = Chem.SDWriter(str(sdf_path))
    writer.write(ethanol)
    writer.close()
    summary = xtalforge.read(str(sdf_path))
    assert summary["n_sites"] == ethanol.GetNumAtoms()
    assert summary["formula"] == "C2 O H6"

    obabel = obabel_path()
    if obabel:
        cif_path = tmp_path / "p1.cif"
        cif_path.write_text(structure.to_format("cif"), encoding="utf-8")
        pdb_path = tmp_path / "p1.pdb"
        pdb_path.write_text(structure.to_format("pdb"), encoding="utf-8")
        for source_path, input_format, output_path, output_format in [
            (pdb_path, "pdb", tmp_path / "ob.cif", "cif"),
            (cif_path, "cif", tmp_path / "ob.cssr", "cssr"),
            (cif_path, "cif", tmp_path / "ob.sdf", "sdf"),
        ]:
            completed = subprocess.run(
                [obabel, f"-i{input_format}", str(source_path), f"-o{output_format}"],
                check=True,
                capture_output=True,
                text=True,
            )
            output_path.write_text(completed.stdout, encoding="utf-8")
            summary = xtalforge.read(str(output_path))
            if output_format == "sdf":
                assert summary["n_sites"] == 8
            else:
                assert summary["n_sites"] == 8 and summary["formula"] == "Na4 Cl4"
