"""GSAS-II profile functions reference (Task 24.5.12).

Pseudo-Voigt and TCH values come from GSAS-II's installed Python/Fortran
routines (``pyd.pypsvoigt`` and ``GSASIIpwd.getFWHM``). The FCJ comparison
uses the GSAS-II ``psvfcj.f90`` profile module compiled with its documented
``CP = DP`` double-precision switch, together with double-precision copies of
the GSAS-II ``psvoigt.for``, ``lorentz.for`` and ``gauleg.for`` routines. The
published binary is single precision; near the FCJ quadrature endpoint its
``F`` factor subtraction loses about four digits, so a 1e-6 comparison needs
the double-precision build of the same source.
"""

from __future__ import annotations

import argparse
import ctypes
import importlib.metadata
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {
    "profile_relative": 1e-6,
    "tch_relative": 1e-6,
    "fcj_relative": 1e-6,
}
STOFW = 2.35482005

PSEUDO_SETS = [
    {"name": "narrow", "center": 20.0, "sigma": 0.005, "gamma": 0.004},
    {"name": "broad", "center": 40.0, "sigma": 0.020, "gamma": 0.010},
    {"name": "lorentzian_rich", "center": 60.0, "sigma": 0.001, "gamma": 0.050},
    {"name": "gaussian_rich", "center": 25.0, "sigma": 0.050, "gamma": 0.020},
]
TCH_SETS = [
    {
        "name": "lab_cu_ka",
        "u": 0.004,
        "v": -0.002,
        "w": 0.012,
        "x": 0.002,
        "y": 0.004,
        "angles": [20.0, 60.0, 110.0],
    },
    {
        "name": "strain_broad",
        "u": 0.008,
        "v": -0.003,
        "w": 0.020,
        "x": 0.010,
        "y": 0.002,
        "angles": [15.0, 45.0, 95.0],
    },
]
FCJ_SETS = [
    {
        "name": "low_angle",
        "center": 20.0,
        "sigma": 0.005,
        "gamma": 0.004,
        "shl": 0.04,
        "offsets": [-0.10, -0.06, -0.03, -0.015, -0.007, 0.0, 0.007, 0.015, 0.03, 0.06, 0.10],
    },
    {
        "name": "mid_angle",
        "center": 60.0,
        "sigma": 0.020,
        "gamma": 0.010,
        "shl": 0.08,
        "offsets": [-0.25, -0.15, -0.08, -0.03, 0.0, 0.03, 0.08, 0.15, 0.25],
    },
    {
        "name": "high_angle",
        "center": 110.0,
        "sigma": 0.010,
        "gamma": 0.020,
        "shl": 0.03,
        "offsets": [-0.15, -0.08, -0.03, 0.0, 0.03, 0.08, 0.15],
    },
]


def load_gsas():
    root = os.environ.get("GSAS2_ROOT")
    if not root:
        raise SystemExit("GSAS2_ROOT must point at a GSAS-II checkout")
    sys.path.insert(0, root)
    from GSASII import GSASIIpwd, GSASIIpath  # noqa: E402

    try:
        version = importlib.metadata.version("gsas2pkg")
    except importlib.metadata.PackageNotFoundError:
        version = GSASIIpath.GetVersionTag() or str(GSASIIpath.GetVersionNumber())
    return Path(root), GSASIIpwd, version


def compile_double_fcj(root: Path, work: Path, gfortran: str) -> ctypes.CDLL:
    powsubs = root / "sources" / "powsubs"
    includes = root / "sources" / "INCLDS"
    site = work / "powsubs"
    site.mkdir()
    (work / "INCLDS").mkdir()
    include_src = includes / "COPYRIGT.FOR"
    if include_src.is_file():
        shutil.copy(include_src, work / "INCLDS" / "COPYRIGT.FOR")
    for name in ("psvfcj.f90", "psvoigt.for", "lorentz.for", "gauleg.for"):
        source = powsubs / name
        text = source.read_text()
        text = text.replace("REAL*4", "REAL*8").replace("real*4", "real*8")
        text = text.replace("CP = SP", "CP = DP")
        (site / name).write_text(text)
    library = work / "libgsasprofiles.so"
    subprocess.run(
        [
            gfortran,
            "-shared",
            "-fPIC",
            "-O2",
            "-fdefault-real-8",
            "-fdefault-double-8",
            f"-I{work / 'INCLDS'}",
            f"-J{work}",
            str(site / "psvfcj.f90"),
            str(site / "psvoigt.for"),
            str(site / "lorentz.for"),
            str(site / "gauleg.for"),
            "-o",
            str(library),
        ],
        check=True,
    )
    return ctypes.CDLL(str(library))


def fcj_reference(lib: ctypes.CDLL):
    routine = lib.get_prof_val_

    def evaluate(center: float, sigma: float, gamma: float, shl: float, x: float) -> float:
        inputs = [sigma * sigma, gamma, shl, 0.0, x, center]
        values = [ctypes.c_double(value) for value in inputs]
        outputs = [ctypes.c_double(0.0) for _ in range(6)]
        arguments = [ctypes.byref(value) for value in values]
        arguments += [ctypes.byref(value) for value in outputs]
        routine(*arguments)
        return outputs[-1].value

    return evaluate


def pseudo_cases(gsas_pwd) -> list[dict]:
    pyd = gsas_pwd.pyd
    cases = []
    for item in PSEUDO_SETS:
        offsets = []
        width = STOFW * item["sigma"] + item["gamma"]
        for index in range(-8, 9):
            offsets.append(round(index * width / 4.0, 12))
        values = [
            float(value) * 100.0
            for value in pyd.pypsvoigt(
                len(offsets),
                offsets,
                item["sigma"] * item["sigma"] * 10000.0,
                item["gamma"] * 100.0,
            )
        ]
        cases.append(
            {
                "name": item["name"],
                "center_deg": item["center"],
                "sigma_deg": item["sigma"],
                "gamma_deg": item["gamma"],
                "offsets_deg": offsets,
                "values_per_deg": values,
            }
        )
    return cases


def tch_cases(gsas_pwd) -> list[dict]:
    pyd = gsas_pwd.pyd
    cases = []
    for item in TCH_SETS:
        scale = (100.0 / STOFW) ** 2
        inst = {
            "Type": ["PXC"],
            "U": [item["u"] * scale],
            "V": [item["v"] * scale],
            "W": [item["w"] * scale],
            "X": [item["y"] * 100.0],
            "Y": [item["x"] * 100.0],
            "Z": [0.0],
        }
        profiles = []
        for angle in item["angles"]:
            theta = math.radians(angle / 2.0)
            tan_theta = math.tan(theta)
            cos_theta = math.cos(theta)
            sigma_cd = math.sqrt(
                max(0.001, inst["U"][0] * tan_theta**2 + inst["V"][0] * tan_theta + inst["W"][0])
            )
            gamma_cd = inst["Z"][0] + inst["X"][0] / cos_theta + inst["Y"][0] * tan_theta
            fwhm = gsas_pwd.getFWHM(angle, inst, 0)
            frac = (gamma_cd / 100.0) / fwhm
            eta = 1.36603 * frac - 0.47719 * frac * frac + 0.11116 * frac**3
            offsets = [round(k * fwhm / 2.0, 12) for k in range(-4, 5)]
            values = [
                float(value) * 100.0
                for value in pyd.pypsvoigt(
                    len(offsets),
                    offsets,
                    sigma_cd * sigma_cd,
                    gamma_cd,
                )
            ]
            profiles.append(
                {
                    "angle_deg": angle,
                    "fwhm_deg": fwhm,
                    "eta": eta,
                    "offsets_deg": offsets,
                    "values_per_deg": values,
                }
            )
        cases.append(
            {
                "name": item["name"],
                "u": item["u"],
                "v": item["v"],
                "w": item["w"],
                "x": item["x"],
                "y": item["y"],
                "profiles": profiles,
            }
        )
    return cases


def fcj_cases(evaluate) -> list[dict]:
    cases = []
    for item in FCJ_SETS:
        values = [
            evaluate(
                item["center"],
                item["sigma"],
                item["gamma"],
                item["shl"],
                item["center"] + offset,
            )
            for offset in item["offsets"]
        ]
        cases.append({**item, "values_per_deg": values})
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    gfortran = os.environ.get("GFORTRAN") or shutil.which("gfortran")
    if not gfortran:
        raise SystemExit("gfortran is required (or set GFORTRAN)")
    root, gsas_pwd, gsas_version = load_gsas()
    version_line = subprocess.run(
        [gfortran, "--version"], capture_output=True, text=True, check=True
    ).stdout.splitlines()[0]
    with tempfile.TemporaryDirectory() as directory:
        lib = compile_double_fcj(root, Path(directory), gfortran)
        evaluate = fcj_reference(lib)
        cases = [
            {"name": "pseudo_voigt", "sets": pseudo_cases(gsas_pwd)},
            {"name": "tch", "sets": tch_cases(gsas_pwd)},
            {"name": "fcj", "sets": fcj_cases(evaluate)},
        ]
    document = common.envelope(
        generator="scripts/reference/diffraction/profiles.py",
        command=(
            "GSAS2_ROOT=<gsas2-install> GFORTRAN=<gfortran> "
            "<python-with-gsas2> scripts/reference/diffraction/profiles.py"
        ),
        inputs=[],
        tool_versions={
            "gsas2pkg": gsas_version,
            "gfortran": version_line,
            "numpy": importlib.metadata.version("numpy"),
        },
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "profiles", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
