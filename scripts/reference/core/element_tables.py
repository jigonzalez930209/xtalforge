"""Element tables and physical constants (Task 24.2.1).

X-ray form factors are the IT92 four-Gaussian fit read from cctbx, neutron
coherent scattering lengths come from the NIST/News 1992 table in cctbx, and
the physical constants are the CODATA 2018 values exposed by scipy.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {
    "xray_relative": 1e-4,
    "neutron_absolute_fm": 1e-9,
    "constant_relative": 1e-12,
}
S_VALUES = [value / 10.0 for value in range(0, 21)]


def element_cases() -> list[dict]:
    from cctbx.eltbx import neutron, xray_scattering

    table = json.loads(
        (common.ROOT / "crates/xtalforge-analysis/data/it92.json").read_text()
    )["coefficients"]
    neutron_table = json.loads(
        (common.ROOT / "crates/xtalforge-analysis/data/neutron.json").read_text()
    )["lengths"]
    cases = []
    for symbol in sorted(table):
        gaussian = xray_scattering.it1992(symbol).fetch()
        form_factors = [float(gaussian.at_x(s)) for s in S_VALUES]
        neutron_fm = None
        try:
            length = neutron.neutron_news_1992_table(symbol).bound_coh_scatt_length()
            neutron_fm = float(length.real)
        except Exception:
            neutron_fm = None
        cases.append(
            {
                "element": symbol,
                "s": S_VALUES,
                "xray_it92": form_factors,
                "neutron_fm": neutron_fm,
                "neutron_angstrom": (
                    None if neutron_fm is None else neutron_fm * 1e-5
                ),
                "embedded_neutron_fm": neutron_table.get(symbol),
            }
        )
    return cases


def constants_case() -> dict:
    import scipy.constants as constants

    electron_volt = constants.e
    atomic_mass = constants.atomic_mass
    speed_of_light = constants.c
    planck = constants.h

    derived = {
        "cm_to_ev": planck * speed_of_light * 100.0 / electron_volt,
        "gpa_per_ev_per_angstrom3": electron_volt * 1e21,
        "cm_per_sqrt_ev_per_a2_amu": math.sqrt(
            electron_volt / (1e-20 * atomic_mass)
        )
        / (2.0 * math.pi * speed_of_light * 100.0),
    }
    return {
        "name": "codata2018",
        "constants": {
            "speed_of_light_m_per_s": speed_of_light,
            "planck_j_s": planck,
            "boltzmann_j_per_k": constants.k,
            "elementary_charge_c": electron_volt,
            "atomic_mass_kg": atomic_mass,
            "avogadro_per_mol": constants.N_A,
        },
        "derived": derived,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = element_cases()
    constants = constants_case()
    document = common.envelope(
        generator="scripts/reference/core/element_tables.py",
        command="python scripts/reference/core/element_tables.py",
        inputs=[],
        tool_versions=common.versions("cctbx-base", "scipy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    document["constants"] = constants
    return common.finish("core", "element_tables", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
