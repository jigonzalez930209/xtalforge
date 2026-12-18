"""Layer-group Python surface checks."""

from __future__ import annotations

from pathlib import Path

import pytest
import xtalforge

ROOT = Path(__file__).resolve().parents[3]


def test_layer_group_surface() -> None:
    text = """data_layer
_cell_length_a 4
_cell_length_b 4
_cell_length_c 20
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0 0 0
C2 C 0.5 0.5 0
"""
    dataset = xtalforge.detect_layer_symmetry(text, 0.001)
    assert 1 <= dataset["number"] <= 80
    assert dataset["operations"]

def test_layer_catalogue_and_representative_layers() -> None:
    groups = xtalforge.layer_groups()
    assert len(groups) == 80
    assert groups[79]["hm_symbol"].lower().replace(" ", "") == "p6/mmm"
    expected = [
        ("tests/corpus/simple/graphene.cif", 80),
        ("tests/reference/symmetry/layers/hbn.cif", 78),
        ("tests/reference/symmetry/layers/mos2.cif", 72),
    ]
    for relative, number in expected:
        text = (ROOT / relative).read_text(encoding="utf-8")
        dataset = xtalforge.detect_layer_symmetry(text, 0.001)
        assert dataset["number"] == number
        assert dataset["operations"]


def test_c60_icosahedral_point_group() -> None:
    text = (ROOT / "tests" / "materials" / "molecules" / "c60.xyz").read_text(
        encoding="utf-8"
    )
    group = xtalforge.molecular_point_group(text, 0.3, "xyz")
    assert group["schoenflies"] == "Ih"
    assert group["order"] == 120


@pytest.mark.parametrize(
    ("name", "symbol", "inversion"),
    [("co2", "D*h", True), ("hcn", "C*v", False)],
)
def test_linear_molecular_point_group(name: str, symbol: str, inversion: bool) -> None:
    text = (
        ROOT / "tests" / "materials" / "molecules" / "cccbdb" / f"{name}.xyz"
    ).read_text(encoding="utf-8")
    group = xtalforge.molecular_point_group(text, 0.3, "xyz")
    assert group["schoenflies"] == symbol
    assert group["order"] == 0
    assert group["proper_rotations"] == 0
    assert group["has_inversion"] is inversion
    assert group["mirrors"] == 0
