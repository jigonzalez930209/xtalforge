"""Smoke tests for the Phase 10 Python surface."""

import hashlib
import json
import math
from pathlib import Path

import pytest

import xtalforge

ROOT = Path(__file__).resolve().parents[3]

MOF5 = (ROOT / "tests" / "corpus" / "prepared" / "MOF-5.cif").read_text()
ADATOQ = (ROOT / "tests" / "external" / "core_mof" / "ADATOQ_clean_pacman.cif").read_text()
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


def test_mof_check_and_pores() -> None:
    report = xtalforge.mof_check(CIF)
    assert isinstance(report["findings"], list)
    pores = xtalforge.mof_pores(CIF, spacing=1.5)
    assert pores["descriptors"]["lcd"] >= 0.0
    assert pores["descriptors"]["pld"] == pores["descriptors"]["pld_voxel"]
    for field in ("di", "df", "dif"):
        assert isinstance(pores["descriptors"][field], float)
        assert math.isfinite(pores["descriptors"][field])
    assert 0 <= pores["descriptors"]["channel_dimension"] <= 3


def test_mof_deconstruction_and_identity() -> None:
    deconstruction = xtalforge.mof_deconstruct(CIF)
    assert isinstance(deconstruction["units"], list)
    identity = xtalforge.mof_mofid(CIF)
    assert identity["mofid"].startswith("MOFid:")
    assert len(identity["mofkey"]) == 64


def test_mof_adsorption_exports() -> None:
    guests = xtalforge.mof_guests()
    assert {guest["name"] for guest in guests} >= {"CO2", "N2", "CH4", "H2", "H2O"}
    widom = xtalforge.mof_widom(CIF, samples=20)
    assert widom["henry"] >= 0.0
    isotherm = xtalforge.mof_gcmc(CIF, pressures=[1.0], steps=10)
    assert len(isotherm["points"]) == 1
    raspa = xtalforge.mof_raspa(CIF)
    assert "MonteCarlo" in raspa["simulation_input"]


def test_mof_modification_exports() -> None:
    defects = xtalforge.mof_defects(CIF, linker_fraction=0.0)
    assert defects["removed_linkers"] == 0
    layers = xtalforge.mof_stack_layers(CIF, layers=2)
    assert len(layers["sites"]) == 16
    mixed = xtalforge.mof_mixed(CIF, [("Si", "Ge")], ordered=False, fraction=1.0)
    assert all(site["element"] == "Ge" for site in mixed["sites"])


def test_mof_forcefield_and_energy_grid() -> None:
    field = xtalforge.mof_forcefield(CIF)
    assert field["hosts"]
    assert "CO2" in field["guests"]
    grid = xtalforge.mof_energy_grid(CIF, spacing=2.0)
    assert grid["maximum"] >= grid["minimum"]
    assert len(grid["shape"]) == 3


def test_mof_cleaning_disorder_and_charge_balance() -> None:
    balance = xtalforge.mof_charge_balance(MOF5)
    assert balance["metals"]
    assert balance["metals"][0]["element"] == "Zn"
    resolved = xtalforge.mof_disorder(MOF5)
    assert resolved["sites"]
    cleaned = xtalforge.mof_solvent_remove(MOF5)
    assert isinstance(cleaned["removed"], list)
    assert cleaned["structure"]["sites"]


def test_mof_open_metal_sites_and_descriptors() -> None:
    sites = xtalforge.mof_open_metal_sites(MOF5)
    assert isinstance(sites, list)
    core = xtalforge.mof_open_metal_sites(ADATOQ, criterion="core")
    assert any(site["element"] == "Ag" for site in core)
    with pytest.raises(xtalforge.InputError):
        xtalforge.mof_open_metal_sites(ADATOQ, criterion="unknown")
    descriptors = xtalforge.mof_descriptors(MOF5)
    assert descriptors["metals"] == ["Zn"]
    assert descriptors["n_atoms"] == 106


def test_mof_functionalization_and_dataset() -> None:
    functionalized = xtalforge.mof_functionalize(MOF5, group="amino", fraction=0.1)
    assert functionalized["n_sites"] == 106
    dataset = xtalforge.mof_dataset(
        ["pcu"], ["Zn4O"], ["benzene"], limit=1, relax=False
    )
    assert len(dataset["records"]) == 1
    assert dataset["built"] == 1


def test_mof_database_and_interpenetration(tmp_path) -> None:
    path = tmp_path / "MOF-5.cif"
    path.write_text(MOF5)
    interpenetrated = xtalforge.mof_interpenetrate(MOF5, 2)
    assert len(interpenetrated["sites"]) == 212
    database = xtalforge.mof_read_database(str(tmp_path))
    assert database["info"]["entries"] == 1
    screened = xtalforge.mof_screen(
        str(tmp_path), limit=1, samples=4, spacing=2.0
    )
    assert len(screened) == 1
    assert xtalforge.mof_deduplicate([MOF5, MOF5]) == [[0, 1]]


def test_mof_fetch_database_uses_the_verified_cache(tmp_path: Path) -> None:
    payload = b"archive"
    expected = hashlib.sha256(payload).hexdigest()
    (tmp_path / "core-mof.zip").write_bytes(payload)
    fetched = json.loads(
        xtalforge.mof_fetch_database(
            "https://example.invalid/core.zip",
            str(tmp_path),
            expected,
            True,
            "core",
        )
    )
    assert fetched["from_cache"] is True
    assert fetched["bytes"] == len(payload)
    assert fetched["sha256"] == expected
    assert fetched["path"].endswith("core-mof.zip")

    (tmp_path / "qmof.zip").write_bytes(payload)
    qmof = json.loads(
        xtalforge.mof_fetch_database(
            "https://example.invalid/qmof.zip",
            str(tmp_path),
            expected,
            True,
            "qmof",
        )
    )
    assert qmof["from_cache"] is True
    assert qmof["path"].endswith("qmof.zip")

    with pytest.raises(xtalforge.InputError) as caught:
        xtalforge.mof_fetch_database(
            "https://example.invalid/core.zip",
            str(tmp_path),
            "0" * 64,
            True,
            "core",
        )
    assert caught.value.args[0] == "invalid_input"
    assert "SHA-256 mismatch" in str(caught.value)


def test_zeo_run_parses_the_engine_channels(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    channels = """Channels: 1
Pore Volume (A^3): 1234.5
Accessible volume (A^3): 1000.25
Surface Area (A^2): 2500.75
largest included sphere (A): 12.5
Largest Free Sphere (A): 9.25
Pore Limiting Diameter (A): 3.5
"""
    script = tmp_path / "zeo++"
    script.write_text(
        "#!/bin/sh\n"
        'if [ "$1" = "-h" ]; then echo "fake zeo++ 0.3"; exit 0; fi\n'
        + "".join(
            f"echo {line!r}\n" for line in channels.splitlines()
        )
    )
    script.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path))
    result = xtalforge.zeo_run(CIF, probe=1.2, samples=100)
    assert result == {
        "pore_volume": 1234.5,
        "accessible_volume": 1000.25,
        "surface_area": 2500.75,
        "largest_included_sphere": 12.5,
        "largest_free_sphere": 9.25,
        "pore_limiting_diameter": 3.5,
    }
    with pytest.raises(xtalforge.InputError) as caught:
        xtalforge.zeo_run(CIF, probe=-1.0)
    assert caught.value.args[0] == "invalid_input"
    assert "probe radius" in str(caught.value)


def test_zeo_channel_parser() -> None:
    channels = """Channels: 1
Pore Volume (A^3): 1234.5
Accessible volume (A^3): 1000.25
Surface Area (A^2): 2500.75
largest included sphere (A): 12.5
Largest Free Sphere: 9.25
Pore Limiting Diameter (A): 3.5
"""
    parsed = xtalforge.zeo_parse(channels)
    assert parsed["pore_volume"] == 1234.5
    assert parsed["pore_limiting_diameter"] == 3.5
