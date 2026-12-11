"""Scene summary Python surface checks."""

from __future__ import annotations

from pathlib import Path

import xtalforge


def test_view_scene_and_stl() -> None:
    text = (Path(__file__).parents[3] / "tests" / "corpus" / "simple" / "Si.cif").read_text(
        encoding="utf-8"
    )
    scene = xtalforge.scene_summary(text, "space-fill", 1.0)
    assert scene["atoms"] == 8
    assert scene["cell_edges"] == 12
    stl = xtalforge.mesh_stl(text, "space-fill")
    assert stl.startswith("solid")
    assert "facet normal" in stl
