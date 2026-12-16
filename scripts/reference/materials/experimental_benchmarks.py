"""Published MOF and zeolite BET/pore benchmarks (Task 24.9.6).

The published values are hard-coded from the cited papers. Geometric surface
areas are computed by xtalforge with a 1.82 A nitrogen probe and a 1.5 A
grid; LCD uses the radical Voronoi network and PLD the voxel percolation
value. The deviations are recorded for the validation report and are not
pass/fail criteria.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SPACING = 1.5
PROBE = 1.82
TOLERANCES = {"geometric_repeatability": 1e-6}

LITERATURE = [
    {
        "name": "HKUST-1",
        "file": "tests/corpus/prepared/HKUST-1.cif",
        "kind": "mof",
        "bet_m2_g": 1500.0,
        "bet_doi": "10.1039/d1ta08021k",
        "pore_diameter_a": 11.3,
        "pore_kind": "lcd",
        "pore_doi": "10.1039/d1ta08021k",
    },
    {
        "name": "MOF-5",
        "file": "tests/corpus/prepared/MOF-5.cif",
        "kind": "mof",
        "bet_m2_g": 3800.0,
        "bet_doi": "10.1021/ja076877g",
        "pore_diameter_a": 15.0,
        "pore_kind": "lcd",
        "pore_doi": "10.1016/j.micromeso.2013.11.015",
    },
    {
        "name": "ZIF-8",
        "file": "tests/corpus/prepared/ZIF-8.cif",
        "kind": "mof",
        "bet_m2_g": 1630.0,
        "bet_doi": "10.1073/pnas.0602439103",
        "pore_diameter_a": 11.6,
        "pore_kind": "lcd",
        "pore_doi": "10.1073/pnas.0602439103",
    },
    {
        "name": "UiO-66",
        "file": "tests/corpus/prepared/UiO-66.cif",
        "kind": "mof",
        "bet_m2_g": 1250.0,
        "bet_doi": "10.1039/d1ta08021k",
        "pore_diameter_a": 8.7,
        "pore_kind": "lcd",
        "pore_doi": "10.1039/d1ta08021k",
    },
    {
        "name": "MOF-74",
        "file": "tests/corpus/prepared/MOF-74.cif",
        "kind": "mof",
        "bet_m2_g": 1580.0,
        "bet_doi": "10.1039/d1ta08021k",
        "pore_diameter_a": 11.8,
        "pore_kind": "lcd",
        "pore_doi": "10.1039/d1ta08021k",
    },
    {
        "name": "MOF-808",
        "file": "tests/corpus/prepared/MOF-808.cif",
        "kind": "mof",
        "bet_m2_g": 2040.0,
        "bet_doi": "10.1039/d1ta08021k",
        "pore_diameter_a": 19.9,
        "pore_kind": "lcd",
        "pore_doi": "10.1039/d1ta08021k",
    },
    {
        "name": "MFI",
        "file": "tests/corpus/simple/MFI.cif",
        "kind": "zeolite",
        "bet_m2_g": 393.0,
        "bet_doi": "10.21926/cr.2202009",
        "pore_diameter_a": 5.4,
        "pore_kind": "pld",
        "pore_doi": "10.21926/cr.2202009",
    },
    {
        "name": "LTA",
        "file": "tests/corpus/simple/LTA.cif",
        "kind": "zeolite",
        "bet_m2_g": 564.0,
        "bet_doi": "10.1016/j.surfin.2026.108989",
        "pore_diameter_a": 4.1,
        "pore_kind": "pld",
        "pore_doi": "10.1007/978-3-662-44324-8_1988",
    },
    {
        "name": "FAU",
        "file": "tests/corpus/simple/FAU.cif",
        "kind": "zeolite",
        "bet_m2_g": 847.0,
        "bet_doi": "10.3390/su151511574",
        "pore_diameter_a": 7.4,
        "pore_kind": "pld",
        "pore_doi": "10.1007/978-3-662-44324-8_1988",
    },
    {
        "name": "SOD",
        "file": "tests/corpus/simple/SOD.cif",
        "kind": "zeolite",
        "bet_m2_g": 0.8,
        "bet_doi": "10.1039/D3CE01012K",
        "pore_diameter_a": 2.7,
        "pore_kind": "pld",
        "pore_doi": "10.1039/D3CE01012K",
    },
]


def relative(actual: float, published: float) -> float:
    return (actual - published) / published


def case_for(entry: dict) -> dict:
    import xtalforge

    path = common.ROOT / entry["file"]
    text = path.read_text(encoding="utf-8")
    result = xtalforge.mof_pores(text, spacing=SPACING, probe=PROBE)
    descriptors = result["descriptors"]
    geometric = {
        "asa_m2_g": float(descriptors["asa_m2_g"]),
        "lcd_a": float(descriptors["lcd"]),
        "pld_a": float(descriptors["pld"]),
        "void_fraction": float(descriptors["void_fraction"]),
        "channel_dimension": int(descriptors["channel_dimension"]),
        "density_g_cm3": float(descriptors["density"]),
    }
    pore_actual = geometric["lcd_a"] if entry["pore_kind"] == "lcd" else geometric["pld_a"]
    return {
        "name": entry["name"],
        "file": entry["file"],
        "kind": entry["kind"],
        "spacing_a": SPACING,
        "probe_radius_a": PROBE,
        "published": {
            "bet_m2_g": entry["bet_m2_g"],
            "bet_doi": entry["bet_doi"],
            "pore_diameter_a": entry["pore_diameter_a"],
            "pore_kind": entry["pore_kind"],
            "pore_doi": entry["pore_doi"],
        },
        "geometric": geometric,
        "deviations": {
            "asa_vs_bet_relative": relative(geometric["asa_m2_g"], entry["bet_m2_g"]),
            "pore_relative": relative(pore_actual, entry["pore_diameter_a"]),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(entry) for entry in LITERATURE]
    inputs = [common.ROOT / entry["file"] for entry in LITERATURE]
    document = common.envelope(
        generator="scripts/reference/materials/experimental_benchmarks.py",
        command="python scripts/reference/materials/experimental_benchmarks.py",
        inputs=inputs,
        tool_versions=common.versions("xtalforge"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "experimental_benchmarks", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
