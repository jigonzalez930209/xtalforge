"""Zeo++-compatible Monte-Carlo porosity fields on the Python surface."""

from __future__ import annotations

import math
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
ROOT = Path(__file__).resolve().parents[3]
MFI = (ROOT / "docs" / "public" / "samples" / "MFI.cif").read_text(encoding="utf-8")
MOF5 = (ROOT / "tests" / "corpus" / "prepared" / "MOF-5.cif").read_text(
    encoding="utf-8"
)


def test_porosity_exposes_monte_carlo_fields() -> None:
    report = xtalforge.porosity(MFI, spacing=0.5, probe=1.2)
    assert isinstance(report, xtalforge.PorosityReport)
    for field in (
        "mc_accessible_surface_area",
        "mc_asa_per_mass",
        "mc_accessible_volume",
        "mc_probe_occupiable_volume",
        "mc_pov_per_mass",
    ):
        assert isinstance(report[field], float)
        assert math.isfinite(report[field])
    assert report["mc_accessible_surface_area"] > 0.0
    assert report["mc_accessible_volume"] > 0.0
    assert report["mc_probe_occupiable_volume"] >= report["mc_accessible_volume"]
    assert 0 <= report["zeo_channel_dimension"] <= 3
    repeated = xtalforge.porosity(MFI, spacing=0.5, probe=1.2)
    assert repeated == report


def test_mof_pores_exposes_monte_carlo_fields() -> None:
    report = xtalforge.mof_pores(MOF5, spacing=1.5, probe=1.2, zeo_radii=True)
    descriptors = report["descriptors"]
    for field in (
        "mc_asa_m2_g",
        "mc_asa_m2_cm3",
        "mc_accessible_volume",
        "mc_void_fraction",
        "mc_probe_occupiable_volume",
        "mc_pov_per_mass",
    ):
        assert isinstance(descriptors[field], float)
        assert math.isfinite(descriptors[field])
    assert descriptors["mc_accessible_volume"] > 0.0
    assert (
        descriptors["mc_probe_occupiable_volume"]
        >= descriptors["mc_accessible_volume"]
    )
    assert 0 <= descriptors["zeo_channel_dimension"] <= 3
