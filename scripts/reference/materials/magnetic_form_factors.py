"""Magnetic form factors from International Tables C 4.4.5 (Task 24.10.4)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

DATA = (
    Path(__file__).resolve().parents[3]
    / "crates"
    / "xtalforge-analysis"
    / "data"
    / "magnetic_form_factors.json"
)
GRID = [0.0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5, 0.7, 1.0]
SELECTED = [
    "Fe1",
    "Fe2",
    "Fe3",
    "Fe4",
    "Mn2",
    "Mn3",
    "Mn4",
    "Ni2",
    "Ni3",
    "Co2",
    "Co3",
    "Cr2",
    "Cr3",
    "Cu2",
    "Gd3",
    "Ho3",
    "Tb3",
    "Dy3",
    "Er3",
]
TOLERANCES = {"coefficient_absolute": 1e-12, "value_relative": 1e-6}


def table() -> dict:
    import periodictable

    ions = {}
    for element in periodictable.elements:
        for charge in range(0, 5):
            try:
                ion = element.ion[charge]
            except Exception:
                continue
            form = getattr(ion, "magnetic_ff", None)
            if not form or charge not in form:
                continue
            entry = form[charge]
            if not hasattr(entry, "j0") or not hasattr(entry, "j2"):
                continue
            ions[f"{element.symbol}{charge}"] = {
                "j0": [float(value) for value in entry.j0],
                "j2": [float(value) for value in entry.j2],
            }
    return ions


def j0_value(coefficients: list[float], s: float) -> float:
    import math

    a, alpha, b, beta, c, gamma, d = coefficients
    s2 = s * s
    return (
        a * math.exp(-alpha * s2)
        + b * math.exp(-beta * s2)
        + c * math.exp(-gamma * s2)
        + d
    )


def j2_value(coefficients: list[float], s: float) -> float:
    return s * s * j0_value(coefficients, s)


def write_data(ions: dict, check: bool) -> int:
    document = {
        "source": "Brown, International Tables for Crystallography Vol. C, section 4.4.5; "
        "values as distributed with periodictable 2.1.0 (public domain)",
        "ions": ions,
    }
    text = json.dumps(document, indent=1, sort_keys=True) + "\n"
    if check:
        if not DATA.is_file():
            print(f"missing {DATA}", file=sys.stderr)
            return 1
        if DATA.read_text() != text:
            print(f"data drift: {DATA}", file=sys.stderr)
            return 1
        return 0
    DATA.parent.mkdir(parents=True, exist_ok=True)
    DATA.write_text(text)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    ions = table()
    if write_data(ions, arguments.check) != 0:
        return 1
    cases = []
    for name in SELECTED:
        if name not in ions:
            continue
        coefficients = ions[name]
        cases.append(
            {
                "name": name,
                "j0": coefficients["j0"],
                "j2": coefficients["j2"],
                "grid": GRID,
                "j0_values": [j0_value(coefficients["j0"], s) for s in GRID],
                "j2_values": [j2_value(coefficients["j2"], s) for s in GRID],
            }
        )
    document = common.envelope(
        generator="scripts/reference/materials/magnetic_form_factors.py",
        command="python scripts/reference/materials/magnetic_form_factors.py",
        inputs=[],
        tool_versions=common.versions("periodictable"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish(
        "materials", "magnetic_form_factors", document, check=arguments.check
    )


if __name__ == "__main__":
    raise SystemExit(main())
