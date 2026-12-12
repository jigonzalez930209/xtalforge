"""CIF read and P1 expansion reference from gemmi and pymatgen (Task 24.2.3).

For every simple corpus CIF: the gemmi-expanded unit-cell sites (element,
wrapped fractional coordinates, occupancy, label), the pymatgen atom count,
density, reduced formula and Z.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = sorted((common.ROOT / "tests" / "corpus" / "simple").glob("*.cif")) + sorted(
    (common.ROOT / "tests" / "materials").glob("*.cif")
)
TOLERANCES = {"position_A": 5e-4, "density_relative": 1e-3, "count_exact": 0.5}


def wrap(value: float) -> float:
    return value % 1.0


def case_for(path: Path) -> dict:
    import gemmi
    from pymatgen.core import Structure

    small = gemmi.read_small_structure(str(path))
    sites = small.get_all_unit_cell_sites()
    pymatgen = Structure.from_file(str(path))
    composition = pymatgen.composition
    reduced = composition.reduced_composition
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "n_atoms": len(sites),
        "density": pymatgen.density,
        "formula": composition.formula,
        "reduced_formula": reduced.reduced_formula,
        "z": int(round(composition.num_atoms / reduced.num_atoms)) if reduced.num_atoms else 0,
        "atoms": [
            {
                "element": site.element.name,
                "frac": [wrap(value) for value in site.fract],
                "occupancy": site.occ,
                "label": site.label,
            }
            for site in sites
        ],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = []
    inputs = []
    for path in FILES:
        try:
            cases.append(case_for(path))
            inputs.append(path)
        except Exception as error:  # noqa: BLE001 - recorded per file
            print(f"skip {path.name}: {error}", file=sys.stderr)
    document = common.envelope(
        generator="scripts/reference/core/read_p1.py",
        command="python scripts/reference/core/read_p1.py",
        inputs=inputs,
        tool_versions=common.versions("gemmi", "pymatgen"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "read_p1", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
