"""Ewald energies from pymatgen (Task 24.7.2)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CASES = [
    ("nacl.cif", {"Na": 1.0, "Cl": -1.0}),
    ("cscl.cif", {"Cs": 1.0, "Cl": -1.0}),
    ("zns.cif", {"Zn": 2.0, "S": -2.0}),
    ("caf2.cif", {"Ca": 2.0, "F": -1.0}),
    ("zno.cif", {"Zn": 2.0, "O": -2.0}),
    ("mgo.cif", {"Mg": 2.0, "O": -2.0}),
]
TOLERANCES = {"energy_relative": 1e-7}


def case_for(name: str, charges: dict[str, float]) -> dict:
    from pymatgen.core import Structure
    from pymatgen.analysis.ewald import EwaldSummation

    path = common.ROOT / "tests" / "materials" / name
    structure = Structure.from_file(str(path))
    structure.add_oxidation_state_by_element(charges)
    energy = float(EwaldSummation(structure).total_energy)
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "charges": charges,
        "energy_ev": energy,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(name, charges) for name, charges in CASES]
    document = common.envelope(
        generator="scripts/reference/materials/ewald.py",
        command="python scripts/reference/materials/ewald.py",
        inputs=[common.ROOT / "tests" / "materials" / name for name, _ in CASES],
        tool_versions=common.versions("pymatgen"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "ewald", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
