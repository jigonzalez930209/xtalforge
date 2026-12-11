"""Calculated PXRD reference from pymatgen (Task 24.5.1).

Cu K-alpha pattern, 2 theta 5-80 degrees, normalized intensities. The Rust
test compares positions and intensities on the same cell.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = [
    common.ROOT / "tests" / "corpus" / "simple" / name
    for name in ("Si.cif", "NaCl.cif", "Al2O3.cif", "quartz.cif", "CaF2.cif")
]
TOLERANCES = {
    "position_deg": 1e-3,
    "intensity_relative": 2e-2,
    "pearson": 0.999,
}


def pattern_for(path: Path) -> dict:
    from pymatgen.analysis.diffraction.xrd import XRDCalculator
    from pymatgen.core import Structure

    structure = Structure.from_file(str(path))
    calculator = XRDCalculator(wavelength="CuKa")
    pattern = calculator.get_pattern(structure, two_theta_range=(5.0, 80.0))
    peaks = []
    for two_theta, intensity, hkls in zip(pattern.x, pattern.y, pattern.hkls):
        peaks.append(
            {
                "two_theta": float(two_theta),
                "intensity": float(intensity),
                "hkl": [[int(value) for value in entry["hkl"]] for entry in hkls],
                "multiplicity": sum(int(entry["multiplicity"]) for entry in hkls),
            }
        )
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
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
        cases.append(pattern_for(path))
        inputs.append(path)
    document = common.envelope(
        generator="scripts/reference/diffraction/generate.py",
        command="python scripts/reference/diffraction/generate.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "pxrd_cuka", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
