"""GSAS-II magnetic powder diffraction reference (Task 24.10.3).

Runs the explicit P1 magnetic cells from ``magnetic_structures.py`` through a
GSAS-II magnetic phase simulation at 1.54 A over 5-90 degrees two-theta.  The
magnetic phase comes from the magCIF ``atom_site_moment`` rows; the parent
nuclear phase is not needed because only the magnetic reflection list is
extracted.  Reflection intensities are ``RefList[9] * RefList[11]`` (the
magnetic structure factor squared times the GSAS correction) summed over rows
that share a two-theta position within 1e-6 degrees, with rows below 1e-12 of
the strongest row ignored before grouping so near-zero magnetic extinctions do
not inflate multiplicities.  Peaks are normalized to 100.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MATERIALS = common.ROOT / "tests" / "reference" / "materials"
CASES = (
    {
        "name": "mno",
        "material": "MnO (rocksalt, type-II AFM)",
        "mcif": "tests/reference/materials/magnetic_mno.mcif",
        "source": "tests/materials/mno.cif",
        "propagation_vector": [0.5, 0.5, 0.5],
        "model": "2x2x2 cubic supercell, Mn2+ moments 5 mu_B along c",
    },
    {
        "name": "nio",
        "material": "NiO (rocksalt, type-II AFM)",
        "mcif": "tests/reference/materials/magnetic_nio.mcif",
        "source": "tests/materials/nio.cif",
        "propagation_vector": [0.5, 0.5, 0.5],
        "model": "2x2x2 cubic supercell, Ni2+ moments 2 mu_B along c",
    },
    {
        "name": "fe2o3",
        "material": "alpha-Fe2O3 (hematite, k = 0 AFM model)",
        "mcif": "tests/reference/materials/magnetic_fe2o3.mcif",
        "source": "tests/materials/fe2o3.cif",
        "propagation_vector": [0.0, 0.0, 0.0],
        "model": "hexagonal conventional cell, Fe3+ moments 5 mu_B along c",
    },
)
WAVELENGTH = 1.54
TWO_THETA_RANGE = [5.0, 90.0]
STEP = 0.05
TOLERANCES = {
    "two_theta_degree": 1e-6,
    "d_angstrom": 1e-6,
    "intensity_relative": 1e-3,
}
INSTRUMENT = """\
            123456789012345678901234567890123456789012345678901234567890
INS   BANK      1
INS   HTYPE   PNCR
INS  1 ICONS  1.909000  0.000000       0.0         0       0.0    0       0.0
INS 1I HEAD  DUMMY INCIDENT SPECTRUM FOR NEUTRON SIMULATION
INS 1I ITYP    0    0.0000  180.0000         1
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
    from GSASII import GSASIIpath, GSASIIscriptable

    GSASIIpath.SetBinaryPath()
    try:
        version = importlib.metadata.version("gsas2pkg")
    except importlib.metadata.PackageNotFoundError:
        version = GSASIIpath.GetVersionTag() or str(GSASIIpath.GetVersionNumber())
    return version, GSASIIscriptable


def simulate(case: dict, directory: Path, scriptable) -> dict:
    name = case["name"]
    mcif = common.ROOT / case["mcif"]
    project = scriptable.G2Project(newgpx=str(directory / f"{name}.gpx"))
    phase = project.add_phase(str(mcif), phasename=name, mag=True)
    if phase.data["General"]["Type"] != "magnetic":
        raise RuntimeError(f"GSAS-II did not read {mcif} as a magnetic phase")
    instrument = directory / "instrument.prm"
    instrument.write_text(INSTRUMENT)
    project.add_simulated_powder_histogram(
        "hist",
        str(instrument),
        TWO_THETA_RANGE[0],
        TWO_THETA_RANGE[1],
        Tstep=STEP,
        wavelength=WAVELENGTH,
        phases=[phase],
    )
    project.set_Controls("cycles", 0)
    project.refine()
    histogram = project.histogram(project.histograms()[0].name)
    phase_name = phase.name
    reflections = histogram.data["Reflection Lists"][phase_name]["RefList"]
    rows = []
    for row in reflections:
        multiplicity = float(row[3])
        intensity = float(row[9]) * float(row[11])
        if multiplicity > 0.0:
            rows.append((float(row[5]), float(row[4]), multiplicity, intensity))
    max_row = max((row[3] for row in rows), default=0.0)
    if max_row <= 0.0:
        raise RuntimeError(f"GSAS-II gave no magnetic intensity for {name}")
    groups: list[dict] = []
    for position, d, multiplicity, intensity in rows:
        if intensity <= max_row * 1e-12:
            continue
        group = next(
            (item for item in groups if abs(item["two_theta"] - position) <= 1e-6),
            None,
        )
        if group is None:
            group = {
                "two_theta": position,
                "d": d,
                "multiplicity": 0,
                "intensity": 0.0,
            }
            groups.append(group)
        group["multiplicity"] += multiplicity
        group["intensity"] += intensity
    max_group = max((item["intensity"] for item in groups), default=0.0)
    peaks = []
    for item in sorted(groups, key=lambda value: value["two_theta"]):
        if item["intensity"] <= max_group * 1e-12:
            continue
        peaks.append(
            {
                "two_theta": float(item["two_theta"]),
                "d": float(item["d"]),
                "multiplicity": int(round(item["multiplicity"])),
                "intensity": 100.0 * float(item["intensity"]) / max_group,
            }
        )
    if not peaks:
        raise RuntimeError(f"GSAS-II gave no magnetic peaks for {name}")
    return {
        **{key: case[key] for key in ("name", "material", "mcif", "source", "propagation_vector", "model")},
        "wavelength": WAVELENGTH,
        "two_theta_range": TWO_THETA_RANGE,
        "peaks": peaks,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    with tempfile.TemporaryDirectory() as work:
        directory = Path(work)
        previous = os.getcwd()
        os.chdir(directory)
        try:
            version, scriptable = load_gsas()
            cases = [simulate(case, directory, scriptable) for case in CASES]
        finally:
            os.chdir(previous)
    document = common.envelope(
        generator="scripts/reference/materials/magnetic_powder_gsas.py",
        command=(
            "GSAS2_ROOT=<gsas2-install> <gsas2-python> "
            "scripts/reference/materials/magnetic_powder_gsas.py"
        ),
        inputs=[MATERIALS / Path(case["mcif"]).name for case in CASES],
        tool_versions={
            "gsas2pkg": version,
            "numpy": importlib.metadata.version("numpy"),
        },
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish(
        "materials", "magnetic_powder_gsas", document, check=arguments.check
    )


if __name__ == "__main__":
    raise SystemExit(main())
