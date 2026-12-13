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


def _write(atoms) -> str:
    import tempfile
    from pathlib import Path

    from ase.io import write

    handle, name = tempfile.mkstemp(suffix=".cif")
    Path(name).unlink(missing_ok=True)
    write(name, atoms)
    text = Path(name).read_text(encoding="utf-8")
    Path(name).unlink(missing_ok=True)
    return text


def _sorted_columns(rows) -> "object":
    import numpy as np

    return np.sort(np.array(rows), axis=0)


def test_descriptor_invariance() -> None:
    import numpy as np
    from ase import Atoms

    text = (ROOT / "tests" / "corpus" / "simple" / "NaCl.cif").read_text()
    document = xtalforge.read_structure(text, "cif")
    p1 = document["p1"]
    atoms = Atoms(
        symbols=p1["elements"],
        positions=np.array(p1["cart"]),
        cell=np.array(document["lattice"]["matrix"]),
        pbc=True,
    )
    soap = xtalforge.soap_descriptor(
        text, cutoff=4.0, n_max=2, l_max=1, sigma=0.5, average=False
    )
    acsf = xtalforge.acsf_descriptor(text, cutoff=5.0, average=False)
    mbtr = xtalforge.mbtr_descriptor(text, cutoff=8.0, grid=8, sigma=0.1)

    rotated = atoms.copy()
    rotated.rotate(37.0, "z", rotate_cell=True)
    rotated_text = _write(rotated)
    assert np.allclose(
        _sorted_columns(
            xtalforge.soap_descriptor(
                rotated_text, cutoff=4.0, n_max=2, l_max=1, sigma=0.5, average=False
            )["rows"]
        ),
        _sorted_columns(soap["rows"]),
        atol=1e-9,
    )
    assert np.allclose(
        _sorted_columns(
            xtalforge.acsf_descriptor(rotated_text, cutoff=5.0, average=False)["rows"]
        ),
        _sorted_columns(acsf["rows"]),
        atol=1e-9,
    )
    assert np.allclose(
        np.array(
            xtalforge.mbtr_descriptor(
                rotated_text, cutoff=8.0, grid=8, sigma=0.1
            )["features"]
        ),
        np.array(mbtr["features"]),
        atol=1e-9,
    )

    permutation = np.random.default_rng(7).permutation(len(atoms))
    permuted_text = _write(atoms[permutation])
    assert np.allclose(
        _sorted_columns(
            xtalforge.acsf_descriptor(permuted_text, cutoff=5.0, average=False)["rows"]
        ),
        _sorted_columns(acsf["rows"]),
        atol=1e-9,
    )
    assert np.allclose(
        np.array(
            xtalforge.mbtr_descriptor(
                permuted_text, cutoff=8.0, grid=8, sigma=0.1
            )["features"]
        ),
        np.array(mbtr["features"]),
        atol=1e-9,
    )

    supercell_text = _write(atoms * (2, 1, 1))
    supercell = _sorted_columns(
        xtalforge.acsf_descriptor(supercell_text, cutoff=5.0, average=False)["rows"]
    )
    base = _sorted_columns(acsf["rows"])
    assert supercell.shape[0] == 2 * base.shape[0]
    assert np.allclose(
        supercell, _sorted_columns(np.vstack([base, base])), atol=1e-9
    )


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
