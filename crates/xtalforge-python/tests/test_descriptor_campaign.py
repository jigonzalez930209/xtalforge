"""DScribe descriptor campaign over the catalogue and CoRE subset (Task 24.13.2)."""

import json
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
pytest.importorskip("dscribe")
pytest.importorskip("ase")

ROOT = Path(__file__).parents[3]
FIXTURE = ROOT / "tests" / "reference" / "materials" / "descriptors_dscribe.json"
TOLERANCES = {"soap": 5e-4, "acsf": 5e-6, "mbtr": 5e-6}


def test_campaign_summary() -> None:
    document = json.loads(FIXTURE.read_text(encoding="utf-8"))
    assert document["tolerances"] == TOLERANCES
    summary = document["summary"]
    assert summary["total"] == 90
    assert summary["read_failed"] == 1
    assert summary["skipped_large"] == 11
    assert summary["skipped_disorder"] == 10
    assert summary["soap_measured"] == 68
    assert summary["acsf_measured"] == 67
    assert summary["mbtr_measured"] == 54
    for name, tolerance in TOLERANCES.items():
        assert summary[f"{name}_passed"] == summary[f"{name}_measured"]
        assert summary[f"{name}_worst"] <= tolerance


def test_measured_cases_stay_inside_the_tolerances() -> None:
    document = json.loads(FIXTURE.read_text(encoding="utf-8"))
    for case in document["cases"]:
        assert case["status"] in {
            "ok",
            "read_failed",
            "skipped_large",
            "skipped_disorder",
        }
        for name, tolerance in TOLERANCES.items():
            status = case.get(f"{name}_status")
            if status != "ok":
                assert case[name] is None
                continue
            assert case[name] <= tolerance
            assert case[f"{name}_passed"] is True


def test_campaign_covers_core_mofs_and_simple_cells() -> None:
    document = json.loads(FIXTURE.read_text(encoding="utf-8"))
    paths = [case["path"] for case in document["cases"]]
    assert any(path.startswith("tests/external/core_mof/") for path in paths)
    assert any(path.startswith("tests/corpus/simple/") for path in paths)
    measured = [
        case
        for case in document["cases"]
        if case.get("soap_status") == "ok" and case.get("acsf_status") == "ok"
    ]
    assert any(
        case["path"].startswith("tests/external/core_mof/") for case in measured
    )
