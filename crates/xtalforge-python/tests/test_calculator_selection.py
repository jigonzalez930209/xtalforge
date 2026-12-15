"""Calculator selection for in-process GFN methods (Task 23.3.3)."""

from pathlib import Path

import pytest

import xtalforge

ROOT = Path(__file__).resolve().parents[3]
WATER = (ROOT / "tests" / "materials" / "molecules" / "water.xyz").read_text()


def test_ff_energy_selects_each_gfn_method() -> None:
    for engine, expected in [
        ("gfn0", -118.8258287842875),
        ("gfn1", -156.96706872812376),
        ("gfn2", -137.96738258037362),
    ]:
        energy = xtalforge.ff_energy(WATER, engine=engine)
        assert energy == pytest.approx(expected, rel=1e-9)
        object_energy = xtalforge.Structure(WATER).ff_energy(engine)
        assert object_energy == pytest.approx(expected, rel=1e-9)


def test_gfn2_optimize_and_unknown_engine() -> None:
    result = xtalforge.ff_optimize(
        WATER, max_steps=1, force_tolerance=1000.0, engine="gfn2"
    )
    assert result["steps"] == 0
    assert result["converged"] is True
    assert result["energy"] == pytest.approx(-137.96738258037362, rel=1e-9)
    with pytest.raises(xtalforge.XtalforgeError) as caught:
        xtalforge.ff_energy(WATER, engine="nope")
    assert caught.value.args[0] == "unknown_calculator"
    assert "nope" in str(caught.value)
    with pytest.raises(xtalforge.XtalforgeError) as caught:
        xtalforge.ff_optimize(WATER, max_steps=1, engine="gfn0")
    assert "GFN2" in str(caught.value)
