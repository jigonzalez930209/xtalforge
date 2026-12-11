"""Layer-group Python surface checks."""

from __future__ import annotations

import xtalforge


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
