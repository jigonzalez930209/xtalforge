"""Runtime deprecation warnings on the Python surface (Task 23.4.2)."""

from __future__ import annotations

import warnings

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


def test_interpolate_structures_warns_once_per_process() -> None:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        first = xtalforge.interpolate_structures(CIF, CIF, 2)
        second = xtalforge.interpolate_structures(CIF, CIF, 2)
    assert len(first) == 2
    assert len(second) == 2
    messages = [
        str(item.message)
        for item in caught
        if issubclass(item.category, DeprecationWarning)
    ]
    assert len(messages) == 1, messages
    assert "interpolate_structures" in messages[0]
    assert "interpolate" in messages[0]
    assert "docs/guide/deprecation.md" in messages[0]


def test_interpolate_does_not_warn() -> None:
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        frames = xtalforge.interpolate(CIF, CIF, 2)
    assert len(frames) == 2
    assert not [
        item for item in caught if issubclass(item.category, DeprecationWarning)
    ]
