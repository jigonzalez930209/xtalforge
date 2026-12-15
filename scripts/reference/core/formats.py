"""Cross-tool format reference from ASE, pymatgen, gemmi and RDKit (Task 24.2.4).

The reference contains files written by independent tools in every structure
format, a Gaussian cube written by ASE with bit-exact parsed values, an ASE
XDATCAR and an ASE multi-frame extended XYZ trajectory. The Rust test reads
each text with xtalforge and compares positions, cells and per-atom columns.
"""

from __future__ import annotations

import argparse
import io
import json
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

ROOT = common.ROOT
CORPUS = ROOT / "tests" / "corpus" / "simple" / "NaCl.cif"
TOLERANCES = {
    "cif_position_A": 1e-5,
    "poscar_position_A": 1e-5,
    "xyz_position_A": 1e-5,
    "extxyz_position_A": 1e-5,
    "pmg_position_A": 1e-9,
    "cssr_position_A": 1e-3,
    "gen_position_A": 1e-5,
    "lammps_position_A": 1e-9,
    "shelx_position_A": 1e-5,
    "pdb_position_A": 1e-3,
    "mmcif_position_A": 1e-3,
    "sdf_position_A": 1e-4,
    "xdatcar_position_A": 1e-5,
    "trajectory_position_A": 1e-5,
    "lattice_A": 1e-5,
    "cube_geometry_A": 1e-5,
    "cube_value_bits": 0.0,
}


def source_structure():
    from pymatgen.core import Structure
    from pymatgen.io.cif import CifParser

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        parsed = CifParser.from_str(CORPUS.read_text(encoding="utf-8")).parse_structures(
            primitive=False
        )[0]
    return Structure(
        parsed.lattice,
        [site.specie.symbol for site in parsed],
        [site.frac_coords.tolist() for site in parsed],
    )


def expected_periodic(structure) -> dict:
    return {
        "periodic": True,
        "lattice": structure.lattice.matrix.tolist(),
        "atoms": [
            {"element": site.specie.symbol, "frac": site.frac_coords.tolist()}
            for site in structure
        ],
    }


def write_text(format_name: str, atoms, **kwargs) -> str:
    import ase.io

    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "structure"
        ase.io.write(str(path), atoms, format=format_name, **kwargs)
        return path.read_text(encoding="utf-8")


def structure_cases(structure) -> list[dict]:
    import ase.io
    from ase import Atoms
    from pymatgen.io.ase import AseAtomsAdaptor
    from pymatgen.io.cif import CifWriter
    from pymatgen.io.cssr import Cssr
    from pymatgen.io.res import ResIO
    from pymatgen.io.vasp import Poscar

    atoms = AseAtomsAdaptor.get_atoms(structure)
    base = expected_periodic(structure)
    cases: list[dict] = []

    def add(name: str, format_name: str, tool: str, content: str, **extra) -> None:
        cases.append(
            {
                "kind": "structure",
                "name": name,
                "format": format_name,
                "tool": tool,
                "content": content,
                **base,
                **extra,
            }
        )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        add(
            "pymatgen-cif",
            "cif",
            "pymatgen",
            str(CifWriter(structure, symprec=None)),
            tolerance_key="cif_position_A",
        )
        add(
            "pymatgen-poscar",
            "poscar",
            "pymatgen",
            str(Poscar(structure)),
            tolerance_key="poscar_position_A",
        )
        add(
            "pymatgen-json",
            "pmg-json",
            "pymatgen",
            structure.to_json(),
            tolerance_key="pmg_position_A",
        )
        add(
            "pymatgen-cssr",
            "cssr",
            "pymatgen",
            str(Cssr(structure)),
            tolerance_key="cssr_position_A",
        )
        add(
            "pymatgen-shelx",
            "shelx",
            "pymatgen",
            ResIO.structure_to_str(structure),
            tolerance_key="shelx_position_A",
        )
    add(
        "ase-cif",
        "cif",
        "ase",
        write_text("cif", atoms),
        tolerance_key="cif_position_A",
    )
    add(
        "ase-poscar",
        "poscar",
        "ase",
        write_text("vasp", atoms),
        tolerance_key="poscar_position_A",
    )
    add(
        "ase-gen",
        "gen",
        "ase",
        write_text("gen", atoms),
        tolerance_key="gen_position_A",
    )
    add(
        "ase-lammps-data",
        "lammps-data",
        "ase",
        write_text("lammps-data", atoms, atom_style="full", masses=True),
        tolerance_key="lammps_position_A",
    )
    add(
        "ase-shelx",
        "shelx",
        "ase",
        write_text("res", atoms),
        tolerance_key="shelx_position_A",
    )
    add(
        "ase-pdb",
        "pdb",
        "ase",
        write_text("proteindatabank", atoms),
        tolerance_key="pdb_position_A",
    )

    plain_xyz = write_text("xyz", atoms)
    base_molecule = {
        "periodic": False,
        "atoms": [
            {"element": symbol, "cart": position.tolist()}
            for symbol, position in zip(atoms.get_chemical_symbols(), atoms.positions)
        ],
    }
    cases.append(
        {
            "kind": "structure",
            "name": "ase-xyz",
            "format": "xyz",
            "tool": "ase",
            "content": plain_xyz,
            "tolerance_key": "xyz_position_A",
            **base_molecule,
        }
    )

    with_columns = atoms.copy()
    forces = np.arange(24, dtype=float).reshape(8, 3) * 0.1
    charge = np.linspace(-1.0, 1.0, 8)
    with_columns.set_array("forces", forces)
    with_columns.set_array("charge", charge)
    with_columns.info["energy"] = -12.5
    with_columns.info["step"] = 4
    cases.append(
        {
            "kind": "structure",
            "name": "ase-extxyz",
            "format": "extxyz",
            "tool": "ase",
            "content": write_text("extxyz", with_columns),
            "tolerance_key": "extxyz_position_A",
            **base,
            "props": {
                "forces": forces.tolist(),
                "charge": charge.tolist(),
            },
            "metadata": {"energy": "-12.5", "step": "4"},
        }
    )

    import gemmi

    with tempfile.TemporaryDirectory() as directory:
        pdb_path = Path(directory) / "ase.pdb"
        pdb_path.write_text(write_text("proteindatabank", atoms), encoding="utf-8")
        gemmi_structure = gemmi.read_structure(str(pdb_path))
        mmcif = gemmi_structure.make_mmcif_document().as_string()
        pdb_out = Path(directory) / "gemmi.pdb"
        gemmi_structure.write_minimal_pdb(str(pdb_out))
        gemmi_pdb = pdb_out.read_text(encoding="utf-8")
    add(
        "gemmi-mmcif",
        "mmcif",
        "gemmi",
        mmcif,
        tolerance_key="mmcif_position_A",
    )
    add(
        "gemmi-pdb",
        "pdb",
        "gemmi",
        gemmi_pdb,
        tolerance_key="pdb_position_A",
    )

    from rdkit import Chem
    from rdkit.Chem import AllChem

    molecule = Chem.AddHs(Chem.MolFromSmiles("CCO"))
    AllChem.EmbedMolecule(molecule, randomSeed=7)
    buffer = io.StringIO()
    writer = Chem.SDWriter(buffer)
    writer.write(molecule)
    writer.close()
    conformer = molecule.GetConformer()
    elements = [atom.GetSymbol() for atom in molecule.GetAtoms()]
    cart = [
        list(conformer.GetAtomPosition(index)) for index in range(molecule.GetNumAtoms())
    ]
    bonds = sorted(
        [
            (
                min(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()),
                max(bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()),
                float(bond.GetBondTypeAsDouble()),
            )
            for bond in molecule.GetBonds()
        ]
    )
    cases.append(
        {
            "kind": "structure",
            "name": "rdkit-sdf",
            "format": "sdf",
            "tool": "rdkit",
            "content": buffer.getvalue(),
            "tolerance_key": "sdf_position_A",
            "periodic": False,
            "lattice": None,
            "atoms": [
                {"element": element, "cart": point}
                for element, point in zip(elements, cart)
            ],
            "bonds": [list(bond) for bond in bonds],
        }
    )

    obabel = Path(sys.executable).parent / "obabel"
    if obabel.is_file():
        with tempfile.TemporaryDirectory() as directory:
            pdb_path = Path(directory) / "ase.pdb"
            pdb_path.write_text(write_text("proteindatabank", atoms), encoding="utf-8")
            completed = subprocess.run(
                [str(obabel), "-ipdb", str(pdb_path), "-ocssr"],
                check=True,
                capture_output=True,
                text=True,
            )
        add(
            "openbabel-cssr",
            "cssr",
            "openbabel",
            completed.stdout.replace(str(pdb_path), "ase.pdb"),
            tolerance_key="cssr_position_A",
        )
    return cases


def cube_case() -> dict:
    import ase.io.cube
    from ase import Atoms

    shape = (3, 2, 4)
    values = np.empty(shape)
    for x in range(shape[0]):
        for y in range(shape[1]):
            for z in range(shape[2]):
                values[x, y, z] = (
                    (x + 1) * 100.0
                    + (y + 1) * 10.0
                    + (z + 1) * 0.125
                    + (x + 2 * y + 3 * z) * 1e-4
                )
    atoms = Atoms(
        "NaCl",
        positions=[[0.0, 0.0, 0.0], [2.81, 2.81, 2.81]],
        cell=[5.62, 5.62, 5.62],
        pbc=True,
    )
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "reference.cube"
        with path.open("w", encoding="utf-8") as handle:
            ase.io.cube.write_cube(
                handle,
                atoms,
                data=values,
                origin=np.array([0.3, 0.2, 0.1]),
                comment="ASE reference cube",
            )
        content = path.read_text(encoding="utf-8")
        with path.open("r", encoding="utf-8") as handle:
            parsed = ase.io.cube.read_cube(handle)
    data = parsed["data"]
    x_fastest = [
        float(data[x, y, z])
        for z in range(shape[2])
        for y in range(shape[1])
        for x in range(shape[0])
    ]
    return {
        "kind": "cube",
        "name": "ase-cube",
        "tool": "ase",
        "content": content,
        "shape": list(shape),
        "origin": np.asarray(parsed["origin"], dtype=float).tolist(),
        "step": np.asarray(parsed["spacing"], dtype=float).tolist(),
        "atoms": [
            {"z": int(number), "position": position.tolist()}
            for number, position in zip(
                parsed["atoms"].get_atomic_numbers(), parsed["atoms"].positions
            )
        ],
        "values_x_fastest": x_fastest,
        "tolerance_key": "cube_value_bits",
    }


def trajectory_cases() -> list[dict]:
    import ase.io.vasp
    from ase import Atoms

    atoms = Atoms(
        "Na4Cl4",
        positions=[
            [0.0, 0.0, 0.0],
            [0.0, 2.81, 2.81],
            [2.81, 0.0, 2.81],
            [2.81, 2.81, 0.0],
            [2.81, 2.81, 2.81],
            [2.81, 0.0, 0.0],
            [0.0, 2.81, 0.0],
            [0.0, 0.0, 2.81],
        ],
        cell=[[5.62, 0.0, 0.0], [0.0, 5.62, 0.0], [0.0, 0.0, 5.62]],
        pbc=True,
    )
    moved = atoms.copy()
    moved.positions[0] = [0.1, 0.0, 0.0]
    buffer = io.StringIO()
    ase.io.vasp.write_vasp_xdatcar(buffer, [atoms, moved])
    xdatcar = buffer.getvalue()
    xdatcar_case = {
        "kind": "xdatcar",
        "name": "ase-xdatcar",
        "tool": "ase",
        "content": xdatcar,
        "elements": atoms.get_chemical_symbols(),
        "lattice": atoms.cell.array.tolist(),
        "frames": [
            frame.get_scaled_positions(wrap=False).tolist()
            for frame in (atoms, moved)
        ],
        "tolerance_key": "xdatcar_position_A",
    }
    first = atoms.copy()
    first.info["energy"] = -1.0
    first.info["step"] = 1
    second = moved.copy()
    second.info["energy"] = -2.0
    second.info["step"] = 2
    buffer = io.StringIO()
    ase.io.write(buffer, [first, second], format="extxyz")
    trajectory_case = {
        "kind": "trajectory",
        "name": "ase-extxyz-trajectory",
        "tool": "ase",
        "content": buffer.getvalue(),
        "elements": atoms.get_chemical_symbols(),
        "lattice": atoms.cell.array.tolist(),
        "frames": [
            frame.get_positions().tolist() for frame in (first, second)
        ],
        "tolerance_key": "trajectory_position_A",
    }
    return [xdatcar_case, trajectory_case]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    structure = source_structure()
    cases = structure_cases(structure) + [cube_case()] + trajectory_cases()
    versions = common.versions(
        "ase", "gemmi", "numpy", "openbabel-wheel", "pymatgen", "rdkit"
    )
    versions["openbabel"] = common.version_of("openbabel-wheel")
    document = common.envelope(
        generator="scripts/reference/core/formats.py",
        command="python scripts/reference/core/formats.py",
        inputs=[CORPUS],
        tool_versions=versions,
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "formats", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
