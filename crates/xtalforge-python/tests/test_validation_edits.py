"""Interpolation and edit validation (Task 24.4.6)."""

from __future__ import annotations

import json
from pathlib import Path

import xtalforge

ROOT = Path(__file__).resolve().parents[3]
INTERPOLATE = json.loads((ROOT / "tests/reference/core/interpolate.json").read_text())["cases"]
SILICON = (ROOT / "tests/materials/variants/si/primitive.cif").read_text()


def cif(case: dict, coordinates: list[list[float]]) -> str:
    a, b, c, alpha, beta, gamma = case["parameters"]
    lines = [
        "data_case",
        f"_cell_length_a {a}",
        f"_cell_length_b {b}",
        f"_cell_length_c {c}",
        f"_cell_angle_alpha {alpha}",
        f"_cell_angle_beta {beta}",
        f"_cell_angle_gamma {gamma}",
        "_symmetry_space_group_name_H-M 'P 1'",
        "loop_",
        "_atom_site_label",
        "_atom_site_type_symbol",
        "_atom_site_fract_x",
        "_atom_site_fract_y",
        "_atom_site_fract_z",
    ]
    for index, (element, frac) in enumerate(zip(case["elements"], coordinates)):
        lines.append(f"{element}{index} {element} {frac[0]} {frac[1]} {frac[2]}")
    return "\n".join(lines) + "\n"


def test_interpolation_matches_pymatgen() -> None:
    for case in INTERPOLATE:
        frames = xtalforge.interpolate(
            cif(case, case["start"]),
            cif(case, case["end"]),
            images=case["images"],
        )
        assert len(frames) == len(case["frames"])
        for frame, expected in zip(frames, case["frames"]):
            for site, reference in zip(frame["sites"], expected):
                for actual, target in zip(site["frac"], reference):
                    delta = actual - target
                    delta -= round(delta)
                    assert abs(delta) <= 1e-12


def test_edit_operations_change_the_expected_sites() -> None:
    edited = xtalforge.edit_structure(
        SILICON, species=[("Si", "Ge")], fraction=0.5, seed=3
    )
    assert sorted(site["element"] for site in edited["sites"]) == ["Ge", "Si"]
    moved = xtalforge.edit_structure(SILICON, move_sites=[(1, [0.4, 0.3, 0.2])])
    assert moved["sites"][1]["frac"] == [0.4, 0.3, 0.2]
    added = xtalforge.edit_structure(SILICON, add=[("C", [0.1, 0.1, 0.1])])
    assert len(added["sites"]) == 3
    removed = xtalforge.edit_structure(SILICON, remove=[0])
    assert len(removed["sites"]) == 1
    wrapped = xtalforge.edit_structure(
        SILICON, move_sites=[(1, [1.2, -0.1, 0.3])], wrap=True
    )
    assert abs(wrapped["sites"][1]["frac"][0] - 0.2) <= 1e-12
    assert abs(wrapped["sites"][1]["frac"][1] - 0.9) <= 1e-12
    assert abs(wrapped["sites"][1]["frac"][2] - 0.3) <= 1e-12
