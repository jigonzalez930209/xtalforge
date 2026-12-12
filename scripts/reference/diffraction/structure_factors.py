"""Single-crystal structure factors on the IT92 model (Task 24.5.2/24.5.11).

gemmi supplies the symmetry expansion and rotates each site's Cartesian
anisotropic `U_ij` into the image frame (`R_cart U R_cart^T`); cctbx supplies
the IT92 form factors. The sum is an independent Python implementation of the
same model as the Rust engine. The fixture stores every reflection in the
5-80 degree Cu K-alpha window.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

from cctbx.eltbx import xray_scattering  # noqa: E402
import gemmi  # noqa: E402

FILES = [
    common.ROOT / "tests" / "corpus" / "simple" / name
    for name in ("Si.cif", "NaCl.cif", "CaF2.cif")
]
WAVELENGTH = 1.54184
TOLERANCES = {
    "amplitude_relative": 1e-6,
    "phase_deg": 1e-4,
    "intensity_relative": 1e-4,
}


def form_factor(symbol: str, s: float) -> float:
    return float(xray_scattering.it1992(symbol).fetch().at_x(s))


def expanded_atoms(path: Path):
    small = gemmi.read_small_structure(str(path))
    cell = small.cell
    orthogonal = cell.orth.mat
    inverse = orthogonal.inverse()
    operations = small.spacegroup.operations()
    atoms = []
    for site in small.sites:
        for operation in operations:
            position = operation.apply_to_xyz(
                [site.fract.x, site.fract.y, site.fract.z]
            )
            frac = tuple(value % 1.0 for value in position)
            rotation = gemmi.Mat33(
                [
                    [operation.rot[row][column] / 24.0 for column in range(3)]
                    for row in range(3)
                ]
            )
            cartesian = orthogonal.multiply(rotation).multiply(inverse)
            aniso = (
                site.aniso.transformed_by(cartesian)
                if site.aniso.nonzero()
                else None
            )
            atoms.append(
                (
                    site.element.name,
                    frac,
                    float(site.occ),
                    None if aniso is None else float(site.u_iso),
                    aniso,
                )
            )
    unique = {}
    for atom in atoms:
        key = (atom[0], tuple(round(value, 5) for value in atom[1]))
        unique.setdefault(key, atom)
    return cell, list(unique.values())


def case_for(path: Path) -> dict:
    cell, atoms = expanded_atoms(path)
    total_scattering = sum(
        occupancy * form_factor(element, 0.0)
        for element, _, occupancy, _, _ in atoms
    )
    d_min = WAVELENGTH / (2.0 * math.sin(math.radians(40.0)))
    limits = [
        int(math.ceil(length / d_min)) + 1
        for length in (cell.a, cell.b, cell.c)
    ]
    reflections = []
    for h in range(-limits[0], limits[0] + 1):
        for k in range(-limits[1], limits[1] + 1):
            for l in range(-limits[2], limits[2] + 1):
                if h == 0 and k == 0 and l == 0:
                    continue
                d = cell.calculate_d((h, k, l))
                sine = WAVELENGTH / (2.0 * d)
                if sine >= 1.0:
                    continue
                two_theta = math.degrees(2.0 * math.asin(sine))
                if two_theta < 5.0 or two_theta > 80.0:
                    continue
                s = 1.0 / (2.0 * d)
                total = 0.0 + 0.0j
                for element, frac, occupancy, u_iso, aniso in atoms:
                    phase = 2.0 * math.pi * (
                        h * frac[0] + k * frac[1] + l * frac[2]
                    )
                    if aniso is None:
                        exponent = 8.0 * math.pi * math.pi * (u_iso or 0.0) * s * s
                    else:
                        exponent = 2.0 * math.pi * math.pi * (
                            h * h * aniso.u11
                            + k * k * aniso.u22
                            + l * l * aniso.u33
                            + 2.0 * h * k * aniso.u12
                            + 2.0 * h * l * aniso.u13
                            + 2.0 * k * l * aniso.u23
                        )
                    total += (
                        occupancy
                        * form_factor(element, s)
                        * math.exp(-exponent)
                        * complex(math.cos(phase), math.sin(phase))
                    )
                if abs(total) <= 1e-6 * total_scattering:
                    continue
                reflections.append(
                    {
                        "hkl": [h, k, l],
                        "d": float(d),
                        "two_theta": two_theta,
                        "real": total.real,
                        "imaginary": total.imag,
                        "amplitude_squared": abs(total) ** 2,
                    }
                )
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "wavelength": WAVELENGTH,
        "reflections": reflections,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(path) for path in FILES]
    document = common.envelope(
        generator="scripts/reference/diffraction/structure_factors.py",
        command="python scripts/reference/diffraction/structure_factors.py",
        inputs=FILES,
        tool_versions=common.versions("cctbx-base", "gemmi"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "structure_factors", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
