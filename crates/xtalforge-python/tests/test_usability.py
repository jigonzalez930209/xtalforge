"""Tests for the Phase 11 usability surface."""

import json
import os
import tempfile

import pytest

import xtalforge

CIF = """data_Si
_cell_length_a 5.430941
_cell_length_b 5.430941
_cell_length_c 5.430941
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F d -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si 0 0 0
"""


def test_read_write_roundtrip_and_warnings() -> None:
    with tempfile.TemporaryDirectory() as directory:
        cif_path = os.path.join(directory, "si.cif")
        with open(cif_path, "w", encoding="utf-8") as handle:
            handle.write(CIF)
        structure = xtalforge.read(cif_path)
        assert structure["formula"] == "Si8"
        assert isinstance(structure["warnings"], list)
        poscar_path = os.path.join(directory, "si.vasp")
        written = xtalforge.write(poscar_path, CIF, "cif")
        assert written["bytes"] > 0
        rewritten = xtalforge.read(poscar_path)
        assert rewritten["formula"] == "Si8"


def test_molecule_and_sketch() -> None:
    molecule = xtalforge.molecule_from_smiles("c1ccccc1")
    assert molecule["formula"] == "C6"
    assert xtalforge.sketch_roundtrip("c1ccccc1")
    assert xtalforge.sketch_roundtrip("F[C@H](CCCC1C)1") == "F[C@@H]1CCCC1C"
    names = xtalforge.fragment_names()
    assert "Water" in names
    library = xtalforge.fragment_library()
    assert len(library) == 49
    assert any(
        entry["name"] == "Phenyl" and entry["smiles"] == "[*:1]c1ccccc1"
        for entry in library
    )
    fragment = xtalforge.fragment_structure("Water")
    assert fragment["formula"] == "O"
    phenyl = xtalforge.fragment_structure("Phenyl")
    assert phenyl["n_sites"] == 7
    assert sum(site["element"] == "X" for site in phenyl["sites"]) == 1


def test_substitute_and_guest() -> None:
    replaced = xtalforge.substitute_structure(CIF, 0, "Ge")
    assert replaced["sites"][0]["element"] == "Ge"
    host = xtalforge.place_guest_structure(
        CIF,
        [("O", [0.0, 0.0, 0.0])],
        offset=(2.7, 2.7, 2.7),
        clearance=0.3,
    )
    assert any(site["element"] == "O" for site in host["sites"])


def test_error_category_and_threads() -> None:
    input_codes = [
        "invalid_input",
        "invalid_argument",
        "unknown_verb",
        "unknown_document",
        "no_document",
        "io",
        "typing",
        "unknown_element",
        "unknown_type",
        "topology",
        "unknown_calculator",
        "unknown_topology",
        "unknown_block",
        "unknown_preset",
        "unknown_override",
        "workflow_parse",
        "workflow_invalid",
        "workflow_version",
        "inputs",
        "checkpoint",
    ]
    for code in input_codes:
        assert xtalforge.error_category(code) == "input", code
    for code in [
        "quantum",
        "engine_parse",
        "engine_missing",
        "engine_job",
        "engine_unavailable",
    ]:
        assert xtalforge.error_category(code) == "engine", code
    assert xtalforge.error_category("limit_exceeded") == "limit"
    assert xtalforge.error_category("symmetry") == "numerical"
    assert xtalforge.error_category("unsupported") == "unsupported"
    for code in [
        "data",
        "data_compression",
        "data_checksum",
        "data_digest",
        "data_json",
        "json",
        "analysis",
        "unknown_code",
    ]:
        assert xtalforge.error_category(code) == "internal", code
    assert xtalforge.set_threads(1) is True


def test_object_api_numpy_and_batch() -> None:
    structure = xtalforge.Structure(CIF)
    assert structure.formula == "Si8"
    assert len(structure.positions) == 8
    assert len(structure.frac_positions) == 8
    assert len(structure.cell) == 3
    assert len(structure.numbers) == 8
    rebuilt = xtalforge.Structure.from_arrays(
        structure.cell, [int(z) for z in structure.numbers], frac=structure.frac_positions
    )
    assert rebuilt.formula == "Si8"
    moved = structure.set_positions(structure.frac_positions)
    assert moved.n_sites == 8
    dataset = xtalforge.detect_symmetry(structure)
    assert isinstance(dataset, xtalforge.SymmetryDataset)
    assert dataset["number"] == 227
    supercell = xtalforge.supercell(structure, 2, 1, 1)
    assert supercell["formula"] == "Si16"
    batch = __import__("xtalforge.batch", fromlist=["detect_symmetry", "pxrd"])
    assert len(batch.detect_symmetry([CIF])) == 1
    assert len(batch.pxrd([CIF])) == 1


def test_batch_parallel_matches_single_thread() -> None:
    import xtalforge.batch as batch

    cif_b = CIF.replace("Si1 Si", "Ge1 Ge").replace("5.430941", "5.5")
    texts = [CIF, cif_b, CIF, cif_b]
    single = batch.detect_symmetry(texts, threads=1)
    multi = batch.detect_symmetry(texts, threads=4)
    assert json.dumps(single, sort_keys=True) == json.dumps(multi, sort_keys=True)
    assert [item["number"] for item in multi] == [227, 227, 227, 227]
    assert [item["std_elements"][0] for item in multi] == [
        "Si",
        "Ge",
        "Si",
        "Ge",
    ]
    pxrd_single = batch.pxrd(texts, threads=1)
    pxrd_multi = batch.pxrd(texts, threads=4)
    assert json.dumps(pxrd_single, sort_keys=True) == json.dumps(pxrd_multi, sort_keys=True)
    assert len(pxrd_multi) == 4
    assert pxrd_multi[0] != pxrd_multi[1]
    assert pxrd_multi[0] == pxrd_multi[2]
    with tempfile.TemporaryDirectory() as directory:
        paths = []
        for index, text in enumerate(texts):
            path = os.path.join(directory, f"structure-{index}.cif")
            with open(path, "w", encoding="utf-8") as handle:
                handle.write(text)
            paths.append(path)
        read_single = batch.read(paths, threads=1)
        read_multi = batch.read(paths, threads=4)
        assert json.dumps(read_single, sort_keys=True) == json.dumps(
            read_multi, sort_keys=True
        )
        assert [item["formula"] for item in read_multi] == [
            "Si8",
            "Ge8",
            "Si8",
            "Ge8",
        ]
        assert [item["lattice"]["a"] for item in read_multi] == pytest.approx(
            [5.430941, 5.5, 5.430941, 5.5]
        )
    with pytest.raises(ValueError):
        batch.read([], threads=0)
