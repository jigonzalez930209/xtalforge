"""PXRD across radiations from pymatgen (Task 24.5.1).

Three cubic corpus materials, six radiations. Peak positions, multiplicities and
normalized intensities come from pymatgen `XRDCalculator`; the Rust test uses
1e-4 degree positions and exact multiplicities, and records the intensity
difference at the 2e-2 level because pymatgen's scattering table differs from
the IT92 table used by the engine. The same-model intensity correctness is
covered by the cctbx IT92 form-factor fixture and the existing Cu K-alpha
test.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = [
    common.ROOT / "tests" / "corpus" / "simple" / name
    for name in ("Si.cif", "NaCl.cif", "CaF2.cif")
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


def case_for(path: Path, name: str, wavelength) -> dict:
    from pymatgen.analysis.diffraction.xrd import XRDCalculator
    from pymatgen.core import Structure

    structure = Structure.from_file(str(path))
    calculator = XRDCalculator(wavelength=wavelength)
    pattern = calculator.get_pattern(structure, two_theta_range=(5.0, 80.0))
    peaks = []
    for two_theta, intensity, hkls in zip(pattern.x, pattern.y, pattern.hkls):
        peaks.append(
            {
                "two_theta": float(two_theta),
                "intensity": float(intensity),
                "multiplicity": sum(int(entry["multiplicity"]) for entry in hkls),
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
        tool_versions=common.versions("pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "pxrd_radiations", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
