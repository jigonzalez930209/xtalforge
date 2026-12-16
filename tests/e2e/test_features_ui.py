"""Browser checks for the Phase 9 feature panels (Task 23.3.5)."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from pymatgen.analysis.elasticity import ElasticTensor

from support import REFERENCE, open_sample, state

ROOT = Path(__file__).resolve().parents[2]


def _result(page, testid: str) -> dict:
    return json.loads(page.locator(f"[data-testid={testid}]").get_attribute("data-result"))


def _features(page, base_url, sample: str = "Si"):
    open_sample(page, base_url, sample)
    page.get_by_role("button", name="Features", exact=True).click()
    assert page.locator(".tab-section.features").is_visible()


def test_compare_panel_matches_pymatgen(page, base_url):
    _features(page, base_url, "Si")
    page.get_by_role("button", name="Match", exact=True).click()
    page.wait_for_selector("[data-testid=compare-result]", timeout=30_000)
    result = _result(page, "compare-result")
    reference = REFERENCE["phase9"]["matching"]
    assert bool(result["matched"]) is reference["matched"]
    assert abs(float(result["rms"]) - float(reference["rms"])) < 1e-6
    assert result["n_atoms"] == reference["n_atoms"]
    shifted = ROOT / "tests" / "materials" / "variants" / "si" / "origin_shift.cif"
    page.locator("details", has_text="Compare structures").locator("input[type=file]").set_input_files(str(shifted))
    page.get_by_role("button", name="Match", exact=True).click()
    page.wait_for_function(
        "document.querySelector('[data-testid=compare-result]')?.getAttribute('data-result')?.includes('true')",
        timeout=30_000,
    )
    assert _result(page, "compare-result")["matched"] is True


def test_deform_panel_reaches_the_target_volume(page, base_url):
    _features(page, base_url)
    reference = REFERENCE["samples"]["Si"]
    target = float(reference["volume"]) * 1.1
    details = page.locator("details", has_text="Deform structure")
    details.locator("label", has_text="volume").locator("input").fill(f"{target:.8f}")
    details.get_by_role("button", name="Apply deformation", exact=True).click()
    page.wait_for_selector("[data-testid=deform-result]", timeout=30_000)
    result = _result(page, "deform-result")
    assert float(result["volume"]) == pytest.approx(target, rel=1e-4)
    assert float(result["density"]) == pytest.approx(
        float(reference["density"]) / 1.1, rel=1e-4
    )


def test_voronoi_panel_matches_pymatgen_volumes(page, base_url):
    _features(page, base_url)
    page.get_by_role("button", name="Compute Voronoi", exact=True).click()
    page.wait_for_selector("[data-testid=voronoi-result]", timeout=30_000)
    result = _result(page, "voronoi-result")
    reference = REFERENCE["phase9"]["voronoi"]
    assert result["cells"] == reference["n_cells"]
    assert float(result["mean"]) == pytest.approx(reference["mean_volume"], rel=1e-3)
    assert float(result["total"]) == pytest.approx(
        float(REFERENCE["samples"]["Si"]["volume"]), rel=1e-3
    )


def test_wulff_panel_matches_pymatgen_cube(page, base_url):
    _features(page, base_url)
    page.get_by_role("button", name="Build Wulff shape", exact=True).click()
    page.wait_for_selector("[data-testid=wulff-result]", timeout=30_000)
    result = _result(page, "wulff-result")
    reference = REFERENCE["phase9"]["wulff"]["cube"]
    assert float(result["volume"]) == pytest.approx(reference["volume"], rel=1e-6)
    assert float(result["surface_area"]) == pytest.approx(
        reference["surface_area"], rel=1e-6
    )
    assert len(result["vertices"]) == 8 and len(result["facets"]) == 6


def test_rdf_panel_matches_ase_coordination(page, base_url):
    _features(page, base_url)
    page.get_by_role("button", name="Compute RDF", exact=True).click()
    page.wait_for_selector("[data-testid=rdf-result]", timeout=30_000)
    result = _result(page, "rdf-result")
    reference = REFERENCE["phase9"]["rdf"]["Si"]
    assert result["bins"] == reference["bins"]
    assert float(result["density"]) == pytest.approx(reference["density"], rel=1e-6)
    assert float(result["firstPeak"]) == pytest.approx(reference["first_peak"], abs=0.06)
    coordination = REFERENCE["phase9"]["coordination"]["Si"]["coordination"]
    assert float(result["coordination"]) == pytest.approx(coordination, abs=0.25)


def test_elastic_panel_matches_pymatgen_moduli(page, base_url):
    _features(page, base_url)
    page.get_by_role("button", name="Compute elastic tensor", exact=True).click()
    page.wait_for_selector("[data-testid=elastic-result]", timeout=120_000)
    result = _result(page, "elastic-result")
    tensor = ElasticTensor.from_voigt(result["stiffness"])
    assert float(result["bulk_modulus_hill"]) == pytest.approx(float(tensor.k_vrh), rel=1e-6)
    assert float(result["shear_modulus_hill"]) == pytest.approx(float(tensor.g_vrh), rel=1e-6)
    assert float(result["young_modulus"]) == pytest.approx(float(tensor.y_mod) / 1e9, rel=1e-6)
    assert float(result["poisson_ratio"]) == pytest.approx(
        float(tensor.homogeneous_poisson), rel=1e-6
    )
    assert result["stable"] is True
