"""Neutron powder patterns from GSAS-II (Task 24.10.7).

Runs the same four P1 structures as ``neutron_powder.py`` through GSAS-II's
GSASIIscriptable simulation at 1.5406 A. To compare the two implementations
rather than their scattering-length atom tables, the GSAS-II atom table is
set to the NIST values embedded in ``crates/xtalforge-analysis/data/neutron.json``;
the simulation uses Uiso = 0 and zero shift 0, and extracts each reflection
family from the resulting ``RefList`` (position, multiplicity, d and the
normalised integrated intensity Fcalc^2 * intensity_correction).
"""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

INPUT = common.ROOT / "tests" / "reference" / "materials" / "neutron_powder.json"
NEUTRON_TABLE = (
    common.ROOT / "crates" / "xtalforge-analysis" / "data" / "neutron.json"
)
TOLERANCES = {
    "two_theta_degree": 1e-4,
    "intensity_relative": 1e-3,
    "d_angstrom": 1e-6,
}

# Minimal constant-wavelength neutron instrument description accepted by
# GSAS-II's powder reader. The zero offset and peak width do not affect the
# reflection positions or Fcalc^2 * intensity_correction extracted here.
INSTRUMENT = """\
            123456789012345678901234567890123456789012345678901234567890
INS   BANK      1
INS   HTYPE   PNCR
INS  1 ICONS  1.909000  0.000000       0.0         0       0.0    0       0.0
INS  1I HEAD  DUMMY INCIDENT SPECTRUM FOR NEUTRON SIMULATION
INS  1I ITYP    0    0.0000  180.0000         1
INS  1PRCF1     1    6      0.01
INS  1PRCF11   0.354031E+03  -0.760404E+03   0.651592E+03   0.000000E+00
INS  1PRCF12   0.000000E+00   0.000000E+00   0.000000E+00   0.000000E+00
INS  1PRCF2     2    6      0.01
INS  1PRCF21   0.354031E+03  -0.760404E+03   0.651592E+03   0.000000E+00
INS  1PRCF22   0.000000E+00   0.000000E+00
"""


def load_gsas():
    root = os.environ.get("GSAS2_ROOT")
    if root:
        sys.path.insert(0, root)
    try:
        from GSASII import GSASIIpath, GSASIIscriptable, atmdata
    except ModuleNotFoundError as error:
        raise SystemExit(
            "GSAS-II is required; install it in the active Python or set GSAS2_ROOT"
        ) from error
    GSASIIpath.SetBinaryPath()
    return GSASIIpath, GSASIIscriptable, atmdata


def p1_cif(case: dict) -> str:
    lattice = case["lattice"]
    a, b, c = (float(lattice[index][index]) for index in range(3))
    lines = [
        f"data_{case['name']}",
        "_symmetry_space_group_name_H-M   'P 1'",
        "_symmetry_Int_Tables_number   1",
        "loop_",
        "_symmetry_equiv_pos_as_xyz",
        "  'x, y, z'",
        f"_cell_length_a {a}",
        f"_cell_length_b {b}",
        f"_cell_length_c {c}",
        "_cell_angle_alpha 90",
        "_cell_angle_beta 90",
        "_cell_angle_gamma 90",
        "loop_",
        "_atom_site_label",
        "_atom_site_type_symbol",
        "_atom_site_fract_x",
        "_atom_site_fract_y",
        "_atom_site_fract_z",
        "_atom_site_occupancy",
        "_atom_site_U_iso_or_equiv",
    ]
    for index, (element, position) in enumerate(
        zip(case["elements"], case["positions"])
    ):
        lines.append(
            f"{element}{index} {element} {position[0]} {position[1]} "
            f"{position[2]} 1.0 0.0"
        )
    return "\n".join(lines) + "\n"


def simulate(case: dict, work: Path, scriptable) -> dict:
    cif = work / f"{case['name']}.cif"
    cif.write_text(p1_cif(case))
    project = scriptable.G2Project(newgpx=str(work / f"{case['name']}.gpx"))
    phase = project.add_phase(str(cif), phasename=case["name"])
    for atom in phase.data["Atoms"]:
        atom[10] = 0.0  # Uiso = 0, matching the P1 fixture without ADP
    instrument = work / "instrument.prm"
    instrument.write_text(INSTRUMENT)
    histogram = project.add_simulated_powder_histogram(
        "hist",
        str(instrument),
        5.0,
        120.0,
        Tstep=0.05,
        wavelength=float(case["wavelength"]),
        phases=[phase],
    )
    parameters = project.data[histogram.name]["Instrument Parameters"][0]
    parameters["Zero"][0] = 0.0
    parameters["Zero"][1] = 0.0
    project.set_Controls("cycles", 0)
    project.refine()
    result = project.histogram(histogram.name)
    reflections = result.data["Reflection Lists"][case["name"]]["RefList"]
    groups: list[dict] = []
    for row in reflections:
        position = float(row[5])
        if groups and abs(position - groups[-1]["two_theta"]) <= 1e-8:
            group = groups[-1]
        else:
            group = {
                "two_theta": position,
                "d": float(row[4]),
                "multiplicity": 0.0,
                "intensity": 0.0,
            }
            groups.append(group)
        group["multiplicity"] += float(row[3])
        group["intensity"] += float(row[9]) * float(row[11])
    maximum = max((group["intensity"] for group in groups), default=0.0)
    if maximum <= 0.0:
        raise SystemExit(f"GSAS-II gave no intensity for {case['name']}")
    peaks = []
    for group in groups:
        if group["intensity"] <= maximum * 1e-12:
            continue
        peaks.append(
            {
                "two_theta": group["two_theta"],
                "d": group["d"],
                "intensity": 100.0 * group["intensity"] / maximum,
                "multiplicity": int(round(group["multiplicity"])),
            }
        )
    return {
        "name": case["name"],
        "lattice": case["lattice"],
        "elements": case["elements"],
        "positions": case["positions"],
        "wavelength": case["wavelength"],
        "two_theta_range": case["two_theta_range"],
        "peaks": peaks,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    source = json.loads(INPUT.read_text())
    neutron = json.loads(NEUTRON_TABLE.read_text())["lengths"]
    gsas_path, scriptable, atmdata = load_gsas()
    for element, femtometre in neutron.items():
        entry = atmdata.AtmBlens.get(element + "_")
        if entry is not None:
            entry["SL"][0] = femtometre / 10.0  # fm to 1e-12 cm
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        cases = [simulate(case, work, scriptable) for case in source["cases"]]
    try:
        gsas_version = importlib.metadata.version("gsas2pkg")
    except importlib.metadata.PackageNotFoundError:
        gsas_version = str(gsas_path.GetVersionNumber())
    document = common.envelope(
        generator="scripts/reference/materials/neutron_powder_gsas.py",
        command=(
            "GSAS2_ROOT=<gsas2-install> <gsas2-python> "
            "scripts/reference/materials/neutron_powder_gsas.py"
        ),
        inputs=[INPUT, NEUTRON_TABLE],
        tool_versions={
            "gsas2pkg": gsas_version,
            "numpy": importlib.metadata.version("numpy"),
        },
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish(
        "materials", "neutron_powder_gsas", document, check=arguments.check
    )


if __name__ == "__main__":
    raise SystemExit(main())
