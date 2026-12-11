"""Brillouin-zone and rhombohedral band-path Python surface checks."""

from __future__ import annotations

from pathlib import Path

import xtalforge


def test_brillouin_zone_and_rhombohedral_path_surface() -> None:
    alumina = (Path(__file__).parents[3] / "tests" / "materials" / "al2o3.cif").read_text(
        encoding="utf-8"
    )
    rhombohedral = xtalforge.band_path(alumina)
    assert rhombohedral["bravais"] == "hR"
    assert abs(rhombohedral["special_points"]["B"][0] - 0.7662245880965939) < 1e-9
    assert [tuple(segment) for segment in rhombohedral["path"][:2]] == [
        ("G", "L"),
        ("L", "B1"),
    ]
    zone = xtalforge.brillouin_zone(alumina)
    assert len(zone["vertices"]) == 24
    assert len(zone["faces"]) == 14

    centered = (
        Path(__file__).parents[3]
        / "tests"
        / "reference"
        / "symmetry"
        / "brillouin"
        / "oC.cif"
    ).read_text(encoding="utf-8")
    assert xtalforge.band_path(centered)["bravais"] == "oC"
