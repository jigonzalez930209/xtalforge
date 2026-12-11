"""Element reference data from mendeleev (Task 24.2.1).

Atomic weights (CIAAW 2021 via mendeleev 1.3.0), Cordero covalent radii,
Pyykko single/double radii, Bondi and Alvarez vdW radii and the CPK colour.
Lengths are stored in Angstrom.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def value(element, name, scale=1.0):
    raw = getattr(element, name, None)
    if raw is None:
        return None
    try:
        return float(raw) / scale
    except (TypeError, ValueError):
        return None


def build() -> list[dict]:
    import mendeleev

    cases = []
    for z in range(1, 119):
        element = mendeleev.element(z)
        cases.append(
            {
                "z": z,
                "symbol": element.symbol,
                "name": element.name,
                "mass": value(element, "atomic_weight"),
                "covalent_radius": value(element, "covalent_radius_cordero", 100.0),
                "pyykko_single": value(element, "covalent_radius_pyykko", 100.0),
                "pyykko_double": value(element, "covalent_radius_pyykko_double", 100.0),
                "vdw_bondi": value(element, "vdw_radius_bondi", 100.0),
                "vdw_alvarez": value(element, "vdw_radius_alvarez", 100.0),
                "electronegativity": value(element, "en_pauling"),
                "color": element.jmol_color,
            }
        )
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/core/elements.py",
        command="python scripts/reference/core/elements.py",
        inputs=[],
        tool_versions=common.versions("mendeleev"),
        tolerances={"mass_exact": 1e-6, "radius_A": 1e-9},
        cases=build(),
    )
    return common.finish("core", "elements", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
