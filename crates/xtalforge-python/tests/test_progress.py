"""Python progress callbacks, tqdm integration and KeyboardInterrupt cancellation.

Task 23.3.1: long operations accept ``progress=`` and stop cleanly when a
callback, a signal handler or an updater consumer interrupts them.
"""

from __future__ import annotations

import json
import signal
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")

ROOT = Path(__file__).resolve().parents[3]
WATER = (ROOT / "tests" / "materials" / "molecules" / "water.xyz").read_text(encoding="utf-8")
SI = (ROOT / "docs" / "public" / "samples" / "Si.cif").read_text(encoding="utf-8")
CIS = """data_CsCl
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Cs1 Cs 0 0 0 1
Cl1 Cl 0.5 0.5 0.5 1
"""


def _cscl_pattern() -> str:
    import math

    pattern = xtalforge.pxrd(CIS, max_two_theta=70.0, step=0.02)
    lines = []
    for step in range(3001):
        two_theta = 10.0 + step * 0.02
        intensity = 4.0 + 0.05 * (two_theta - 10.0)
        for reflection in pattern["reflections"]:
            delta = (two_theta - reflection["two_theta"]) / 0.1
            gaussian = math.exp(-4.0 * math.log(2.0) * delta * delta)
            lorentzian = 1.0 / (1.0 + 4.0 * delta * delta)
            intensity += reflection["intensity"] * (0.5 * gaussian + 0.5 * lorentzian)
        lines.append(f"{two_theta:.6f} {intensity:.8f}")
    return "\n".join(lines)


def _one_atom_pattern() -> tuple[str, str]:
    golden = json.loads(
        (
            ROOT / "tests" / "golden" / "phase-7" / "pawley" / "one-atom-cubic.json"
        ).read_text(encoding="utf-8")
    )
    cell = golden["cell"]
    cif = f"""data_one
_cell_length_a {cell[0]}
_cell_length_b {cell[1]}
_cell_length_c {cell[2]}
_cell_angle_alpha {cell[3]}
_cell_angle_beta {cell[4]}
_cell_angle_gamma {cell[5]}
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
C1 C 0 0 0 1
"""
    pattern = "\n".join(f"{peak[0]} {peak[1]}" for peak in golden["peaks"])
    return cif, pattern


def _collect() -> tuple[list[dict[str, object]], object]:
    events: list[dict[str, object]] = []

    def callback(event: dict[str, object]) -> None:
        events.append(event)

    return events, callback


def test_powder_progress_events_and_tqdm_updates() -> None:
    cif, pattern = _one_atom_pattern()
    events, callback = _collect()
    pawley = xtalforge.powder_pawley(cif, pattern, profile="gaussian", progress=callback)
    assert pawley["reflections"]
    assert events
    assert any(event["stage"] == "pawley" for event in events)
    assert all("done" in event and "value" in event for event in events)

    updates: list[float] = []

    class Bar:
        def update(self, amount: float) -> None:
            updates.append(float(amount))

    bar = Bar()
    xtalforge.powder_pawley(cif, pattern, profile="gaussian", progress=bar)
    assert updates
    assert all(amount >= 0.0 for amount in updates)

    automatic = xtalforge.powder_automatic(cif, pattern, progress=True)
    assert automatic["steps"]

    cscl = _cscl_pattern()
    lebail = xtalforge.powder_lebail(CIS, cscl, progress=callback)
    assert lebail["intensities"]
    assert any(event["stage"] == "lebail" for event in events)


def test_refine_porosity_optimizer_widom_gcmc_and_workflow_progress(tmp_path: Path) -> None:
    cif = (ROOT / "tests" / "corpus" / "simple" / "TiO2.cif").read_text(encoding="utf-8")
    pattern = (
        ROOT / "tests" / "golden" / "phase-7" / "rietveld" / "rutile.xy"
    ).read_text(encoding="utf-8")
    events, callback = _collect()
    refined = xtalforge.powder_refine(
        cif,
        pattern,
        refine_positions=False,
        refine_zero=True,
        refine_cell=True,
        refine_width=True,
        progress=callback,
    )
    assert refined["stages"]
    assert any(str(event["stage"]).startswith("refine") for event in events)

    events.clear()
    porosity = xtalforge.porosity(SI, spacing=0.25, progress=callback)
    assert porosity["cell_volume"] > 0.0
    assert any(event["stage"] == "porosity_grid" for event in events)

    events.clear()
    optimized = xtalforge.ff_optimize(
        WATER, max_steps=8, force_tolerance=1e-6, progress=callback
    )
    assert optimized["steps"] >= 0
    if events:
        assert events[0]["kind"] == "optimizer"

    events.clear()
    widom = xtalforge.mof_widom(
        SI, guest="CH4", temperature=298.0, samples=128, seed=1, progress=callback
    )
    assert widom["samples"] == 128
    assert any(event["stage"] == "widom" for event in events)

    events.clear()
    gcmc = xtalforge.mof_gcmc(
        SI,
        guest="CH4",
        temperature=298.0,
        pressures=[1.0],
        steps=128,
        seed=1,
        progress=callback,
    )
    assert gcmc["points"]
    assert any(event["stage"] == "gcmc" for event in events)

    events.clear()
    source = tmp_path / "Si.cif"
    source.write_text(SI, encoding="utf-8")
    second = tmp_path / "SiO2.cif"
    second.write_text(SI.replace("Si 0 0 0", "Si 0 0 0"), encoding="utf-8")
    document = json.dumps(
        {
            "workflow_version": 1,
            "name": "inspect",
            "steps": [
                {"kind": "read", "path": "{{input}}"},
                {"kind": "analyse", "name": "info", "verb": "info"},
            ],
        }
    )
    report = xtalforge.Workflow(document).run(
        [str(source), str(second)], progress=callback
    )
    assert report["succeeded"] == 2
    assert any(event["stage"] == "workflow" for event in events)


def test_search_progress_events() -> None:
    events, callback = _collect()
    random = xtalforge.random_search(
        {"Na": 4, "Cl": 4},
        [225],
        structures=2,
        seed=3,
        relax=False,
        progress=callback,
    )
    assert random["generated"] == 2
    assert any(event["stage"] == "random_search" for event in events)

    evolved = xtalforge.evolutionary_search(
        {"Na": 4, "Cl": 4},
        [225],
        population=2,
        generations=1,
        seed=3,
        steps=1,
        progress=callback,
    )
    assert evolved["generations"]
    assert any(event["stage"] == "evolutionary_search" for event in events)


class _Interrupt:
    def __call__(self, event: dict[str, object]) -> None:
        raise KeyboardInterrupt


def test_keyboard_interrupt_cancels_and_is_reraised() -> None:
    cif, pattern = _one_atom_pattern()
    with pytest.raises(KeyboardInterrupt):
        xtalforge.powder_pawley(cif, pattern, profile="gaussian", progress=_Interrupt())

    with pytest.raises(KeyboardInterrupt):
        xtalforge.ff_optimize(
            WATER,
            max_steps=50,
            force_tolerance=1e-8,
            progress=_Interrupt(),
        )

    with pytest.raises(KeyboardInterrupt):
        xtalforge.porosity(SI, spacing=0.08, progress=_Interrupt())

    with pytest.raises(KeyboardInterrupt):
        xtalforge.mof_widom(SI, guest="CH4", samples=100000, progress=_Interrupt())

    with pytest.raises(KeyboardInterrupt):
        xtalforge.mof_gcmc(
            SI,
            guest="CH4",
            pressures=[1.0],
            steps=100000,
            progress=_Interrupt(),
        )

    cscl = _cscl_pattern()
    with pytest.raises(KeyboardInterrupt):
        xtalforge.powder_lebail(CIS, cscl, progress=_Interrupt())

    with pytest.raises(KeyboardInterrupt):
        xtalforge.random_search(
            {"Na": 4, "Cl": 4},
            [225],
            structures=100,
            seed=1,
            relax=False,
            progress=_Interrupt(),
        )


def test_sigint_raised_during_a_callback_is_honoured() -> None:
    def interrupt(event: dict[str, object]) -> None:
        signal.raise_signal(signal.SIGINT)

    with pytest.raises(KeyboardInterrupt):
        xtalforge.mof_widom(SI, guest="CH4", samples=100000, progress=interrupt)
