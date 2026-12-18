"""Dataset Parquet and extxyz import against pyarrow, pandas and ASE
(Task 24.13.3)."""

import json
import subprocess
from pathlib import Path

import numpy as np
import pytest

xtalforge = pytest.importorskip("xtalforge")
pyarrow = pytest.importorskip("pyarrow.parquet")
pandas = pytest.importorskip("pandas")
ase = pytest.importorskip("ase")

ROOT = Path(__file__).parents[3]
CLI = ROOT / "target" / "debug" / "xtalforge"
pytestmark = pytest.mark.skipif(not CLI.is_file(), reason="xtalforge CLI not built")


def run(*arguments: str) -> None:
    subprocess.run(
        [str(CLI), *arguments],
        check=True,
        capture_output=True,
        text=True,
    )


def import_extxyz(tmp_path: Path) -> tuple[ase.Atoms, Path]:
    atoms = ase.Atoms(
        "Si2",
        positions=[[0.0, 0.0, 0.0], [1.35, 1.35, 1.35]],
        cell=[[5.43, 0.0, 0.0], [0.0, 5.43, 0.0], [0.0, 0.0, 5.43]],
        pbc=True,
    )
    path = tmp_path / "si.xyz"
    atoms.write(path, format="extxyz")
    out = tmp_path / "si.jsonl"
    run("ml", "import", str(path), "--format", "extxyz", "--out", str(out))
    return atoms, out


def test_extxyz_import_matches_ase(tmp_path: Path) -> None:
    atoms, out = import_extxyz(tmp_path)
    lines = [json.loads(line) for line in out.read_text(encoding="utf-8").splitlines()]
    assert lines[0]["dataset_version"] == 1
    structure = lines[1]["structure"]
    lattice = structure["lattice"]
    frac = np.array([site["frac"] for site in structure["sites"]])
    cart = frac @ np.array(lattice)
    assert cart == pytest.approx(atoms.get_positions(), abs=1e-9)


def test_parquet_matches_pyarrow_and_pandas(tmp_path: Path) -> None:
    _, jsonl = import_extxyz(tmp_path)
    parquet = tmp_path / "dataset.parquet"
    run("ml", "parquet-write", str(jsonl), "--out", str(parquet))
    table = pyarrow.read_table(parquet)
    frame = pandas.read_parquet(parquet)
    assert table.num_rows == 1
    assert frame["id"].tolist() == ["extxyz-0"]
    back = tmp_path / "back.jsonl"
    run("ml", "parquet-read", str(parquet), "--out", str(back))
    lines = [json.loads(line) for line in back.read_text(encoding="utf-8").splitlines()]
    assert lines[0]["n_records"] == 1
    assert lines[1]["id"] == "extxyz-0"


def test_python_ml_import_matches_ase(tmp_path: Path) -> None:
    atoms, _ = import_extxyz(tmp_path)
    report = xtalforge.ml_import(
        (tmp_path / "si.xyz").read_text(encoding="utf-8"),
        format="extxyz",
        name="si",
    )
    assert report["n_records"] == 1
    lines = [json.loads(line) for line in report["dataset"].splitlines()]
    structure = lines[1]["structure"]
    lattice = structure["lattice"]
    frac = np.array([site["frac"] for site in structure["sites"]])
    assert frac @ np.array(lattice) == pytest.approx(atoms.get_positions(), abs=1e-9)


def test_python_split_keeps_clusters_whole() -> None:
    si = xtalforge.read_structure(
        (ROOT / "tests" / "corpus" / "simple" / "Si.cif").read_text(encoding="utf-8"),
        "cif",
    )
    cscl = xtalforge.read_structure(
        (ROOT / "tests" / "corpus" / "simple" / "CsCl.cif").read_text(encoding="utf-8"),
        "cif",
    )
    records = [
        {"id": "si", "structure": si, "properties": {}},
        {"id": "si-copy", "structure": si, "properties": {}},
        {"id": "cscl", "structure": cscl, "properties": {}},
    ]
    dataset = xtalforge.Dataset(records)
    split = xtalforge.ml_split(
        dataset.to_jsonl(),
        strategy="cluster",
        train=0.5,
        validation=0.25,
        test=0.25,
        seed=7,
    )
    assert split["n_groups"] >= 2
    assignment = {}
    for label, group in zip(split["labels"], split["groups"]):
        assignment.setdefault(group, set()).add(label)
    assert all(len(labels) == 1 for labels in assignment.values())


def test_optimade_partial_occupancy_matches_pymatgen_and_ase() -> None:
    document = {
        "data": [
            {
                "id": "disordered",
                "attributes": {
                    "lattice_vectors": [
                        [5.0, 0.0, 0.0],
                        [0.0, 5.0, 0.0],
                        [0.0, 0.0, 5.0],
                    ],
                    "cartesian_site_positions": [
                        [0.0, 0.0, 0.0],
                        [2.5, 2.5, 2.5],
                    ],
                    "species": [
                        {
                            "name": "FeMn",
                            "chemical_symbols": ["Fe", "Mn"],
                            "concentration": [0.5, 0.5],
                        },
                        {
                            "name": "O",
                            "chemical_symbols": ["O"],
                            "concentration": [1.0],
                        },
                    ],
                    "species_at_sites": ["FeMn", "O"],
                },
            }
        ]
    }
    report = xtalforge.ml_import(json.dumps(document), format="optimade", name="optimade")
    lines = [json.loads(line) for line in report["dataset"].splitlines()]
    structure = lines[1]["structure"]
    sites = structure["sites"]
    assert len(sites) == 3
    lattice = np.array(structure["lattice"])
    grouped: dict[tuple[float, ...], list[tuple[str, float]]] = {}
    for site in sites:
        key = tuple(round(value, 9) for value in site["frac"])
        grouped.setdefault(key, []).append((site["element"], site["occupancy"]))
    assert sorted(grouped[(0.0, 0.0, 0.0)]) == [("Fe", 0.5), ("Mn", 0.5)]
    assert grouped[(0.5, 0.5, 0.5)] == [("O", 1.0)]

    pymatgen = pytest.importorskip("pymatgen.core")
    reference = pymatgen.Structure(
        pymatgen.Lattice(lattice),
        [{"Fe": 0.5, "Mn": 0.5}, {"O": 1.0}],
        [[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        validate_proximity=False,
    )
    for site in reference.sites:
        key = tuple(round(value, 9) for value in site.frac_coords)
        expected = sorted(
            (str(species), float(occupancy))
            for species, occupancy in site.species.items()
        )
        assert sorted(grouped[key]) == expected

    from ase import Atoms

    atoms = Atoms(
        "FeMnO",
        positions=[[0.0, 0.0, 0.0], [0.0, 0.0, 0.0], [2.5, 2.5, 2.5]],
        cell=lattice,
        pbc=True,
    )
    cart = np.array([site["frac"] for site in sites]) @ lattice
    assert sorted(atoms.get_chemical_symbols()) == sorted(
        site["element"] for site in sites
    )
    assert cart == pytest.approx(atoms.get_positions(), abs=1e-9)
