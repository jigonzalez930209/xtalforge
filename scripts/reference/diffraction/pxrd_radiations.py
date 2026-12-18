"""PXRD across radiations from pymatgen (Task 24.5.1).

Five corpus materials, six radiations. Peak positions and normalized
intensities come from pymatgen `XRDCalculator`; multiplicities come from cctbx
because pymatgen's four-index conversion doubles the multiplicity of R-centred
families. The Rust test uses 1e-4 degree positions, exact cctbx multiplicities
and records the intensity difference at the 2e-2 level because pymatgen's
scattering table differs from the IT92 table used by the engine. The
same-model intensity correctness is covered by the cctbx IT92 form-factor
fixture and the existing Cu K-alpha test.
"""

from __future__ import annotations

import argparse
import math
import re
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

from cctbx import xray  # noqa: E402

FILES = [
    common.ROOT / "tests" / "corpus" / "simple" / name
    for name in ("Si.cif", "NaCl.cif", "Al2O3.cif", "quartz.cif", "CaF2.cif")
]
RADIATIONS = {
    "cu-ka": "CuKa",
    "cu-ka1": "CuKa1",
    "mo-ka": "MoKa",
    "co-ka": "CoKa",
    "cr-ka": "CrKa",
    "synchrotron": 0.5,
}
TOLERANCES = {
    "position_deg": 1e-4,
    "intensity_relative": 2e-2,
}


def cctbx_multiplicities(path: Path, wavelength: float) -> list[tuple[float, int]]:
    text = re.sub(r"\b([A-Z][a-z]?)(?:\d*[+-])", r"\1", path.read_text())
    with tempfile.NamedTemporaryFile("w", suffix=".cif", delete=False) as handle:
        handle.write(text)
        temporary = Path(handle.name)
    try:
        structure = list(xray.structure.from_cif(file_path=str(temporary)).values())[0]
    finally:
        temporary.unlink(missing_ok=True)
    d_min = wavelength / (2.0 * math.sin(math.radians(40.0)))
    factors = structure.structure_factors(d_min=d_min).f_calc()
    multiplicities = dict(list(factors.multiplicities()))
    merged: dict[float, int] = {}
    for index, d in zip(list(factors.indices()), list(factors.d_spacings().data())):
        two_theta = math.degrees(2.0 * math.asin(wavelength / (2.0 * d)))
        key = round(two_theta / 1e-6)
        merged[key] = merged.get(key, 0) + multiplicities[
            tuple(int(value) for value in index)
        ]
    return [
        (key * 1e-6, multiplicity) for key, multiplicity in sorted(merged.items())
    ]


def case_for(path: Path, name: str, wavelength) -> dict:
    from pymatgen.analysis.diffraction.xrd import XRDCalculator
    from pymatgen.core import Structure

    structure = Structure.from_file(str(path))
    calculator = XRDCalculator(wavelength=wavelength)
    pattern = calculator.get_pattern(structure, two_theta_range=(5.0, 80.0))
    cctbx = cctbx_multiplicities(path, float(calculator.wavelength))
    peaks = []
    for two_theta, intensity, hkls in zip(pattern.x, pattern.y, pattern.hkls):
        reference = min(cctbx, key=lambda row: abs(row[0] - float(two_theta)))
        multiplicity = (
            reference[1]
            if abs(reference[0] - float(two_theta)) < 1e-3
            else sum(int(entry["multiplicity"]) for entry in hkls)
        )
        peaks.append(
            {
                "two_theta": float(two_theta),
                "intensity": float(intensity),
                "multiplicity": multiplicity,
            }
        )
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "radiation": name,
        "wavelength": float(calculator.wavelength),
        "peaks": peaks,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = []
    inputs = []
    for path in FILES:
        inputs.append(path)
        for name, wavelength in RADIATIONS.items():
            cases.append(case_for(path, name, wavelength))
    document = common.envelope(
        generator="scripts/reference/diffraction/pxrd_radiations.py",
        command="python scripts/reference/diffraction/pxrd_radiations.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen", "cctbx-base", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "pxrd_radiations", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
