"""Single-crystal structure factors on the IT92 model (Task 24.5.2).

The reference is an independent Python sum over the P1 atoms with cctbx's
IT92 form factors, the same model as the Rust engine. It stores every
reflection in the 5-80 degree Cu K-alpha window: hkl, d, 2-theta, real and
imaginary parts and |F|^2. The Rust test compares the same hkl and the HKL
export.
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
from cctbx.eltbx import xray_scattering  # noqa: E402

CHARGE = re.compile(r"\b([A-Z][a-z]?)(?:\d*[+-])")
ELEMENT = re.compile(r"[A-Z][a-z]?")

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


def expanded_sites(path: Path):
    text = CHARGE.sub(r"\1", path.read_text())
    with tempfile.NamedTemporaryFile("w", suffix=".cif", delete=False) as handle:
        handle.write(text)
        temporary = Path(handle.name)
    try:
        structure = list(xray.structure.from_cif(file_path=str(temporary)).values())[0]
    finally:
        temporary.unlink(missing_ok=True)
    sites = []
    for scatterer in structure.expand_to_p1().scatterers():
        u_star = tuple(float(value) for value in scatterer.u_star)
        anisotropic = all(value >= 0.0 for value in u_star)
        sites.append(
            (
                ELEMENT.match(scatterer.scattering_type).group(0),
                tuple(scatterer.site),
                max(0.0, float(scatterer.u_iso)),
                u_star if anisotropic else None,
            )
        )
    return sites


def site_parameters(symbol, frac, sites):
    best = (0.0, None)
    distance = 1.0
    for candidate, position, u_iso, u_star in sites:
        if candidate != symbol:
            continue
        value = sum(
            ((coordinate - target + 0.5) % 1.0 - 0.5) ** 2
            for coordinate, target in zip(frac, position)
        )
        if value < distance:
            best = (u_iso, u_star)
            distance = value
    return best


def case_for(path: Path) -> dict:
    from pymatgen.core import Structure

    structure = Structure.from_file(str(path))
    lattice = structure.lattice
    total_scattering = sum(
        fraction * form_factor(species.symbol, 0.0)
        for site in structure
        for species, fraction in site.species.items()
    )
    sites = expanded_sites(path)
    d_min = WAVELENGTH / (2.0 * math.sin(math.radians(40.0)))
    lengths = lattice.abc
    limits = [int(math.ceil(length / d_min)) + 1 for length in lengths]
    reflections = []
    for h in range(-limits[0], limits[0] + 1):
        for k in range(-limits[1], limits[1] + 1):
            for l in range(-limits[2], limits[2] + 1):
                if h == 0 and k == 0 and l == 0:
                    continue
                d = lattice.d_hkl((h, k, l))
                sine = WAVELENGTH / (2.0 * d)
                if sine >= 1.0:
                    continue
                two_theta = math.degrees(2.0 * math.asin(sine))
                if two_theta < 5.0 or two_theta > 80.0:
                    continue
                s = 1.0 / (2.0 * d)
                total = 0.0 + 0.0j
                for site in structure:
                    for species, fraction in site.species.items():
                        u_iso, u_star = site_parameters(
                            species.symbol, site.frac_coords, sites
                        )
                        if u_star is None:
                            exponent = 8.0 * math.pi * math.pi * u_iso * s * s
                        else:
                            exponent = 2.0 * math.pi * math.pi * (
                                h * h * u_star[0]
                                + k * k * u_star[1]
                                + l * l * u_star[2]
                                + 2.0 * h * k * u_star[3]
                                + 2.0 * h * l * u_star[4]
                                + 2.0 * k * l * u_star[5]
                            )
                        phase = 2.0 * math.pi * (
                            h * site.frac_coords[0]
                            + k * site.frac_coords[1]
                            + l * site.frac_coords[2]
                        )
                        total += (
                            fraction
                            * form_factor(species.symbol, s)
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
        tool_versions=common.versions("cctbx-base", "pymatgen"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "structure_factors", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
