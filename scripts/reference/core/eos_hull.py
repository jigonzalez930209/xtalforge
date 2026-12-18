"""EOS and convex-hull reference from pymatgen and ASE (Task 24.6.7)."""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {
    "eos_relative": 1e-5,
    "hull_absolute": 1e-9,
}
TRUTH = (-10.0, 0.5, 4.0, 20.0)


def birch_murnaghan(volume, e0, b0, bp, v0):
    eta = (v0 / volume) ** (1.0 / 3.0)
    return e0 + 9.0 * b0 * v0 / 16.0 * (eta * eta - 1.0) ** 2 * (
        6.0 + bp * (eta * eta - 1.0) - 4.0 * eta * eta
    )


def vinet(volume, e0, b0, bp, v0):
    eta = (volume / v0) ** (1.0 / 3.0)
    return e0 + 2.0 * b0 * v0 / (bp - 1.0) ** 2 * (
        2.0
        - (5.0 + 3.0 * bp * (eta - 1.0) - 3.0 * eta)
        * math.exp(-3.0 * (bp - 1.0) * (eta - 1.0) / 2.0)
    )


def murnaghan(volume, e0, b0, bp, v0):
    return (
        e0
        + b0 * volume / bp * (((v0 / volume) ** bp) / (bp - 1.0) + 1.0)
        - v0 * b0 / (bp - 1.0)
    )


FORMULAS = {
    "birchmurnaghan": birch_murnaghan,
    "vinet": vinet,
    "murnaghan": murnaghan,
}


def eos_cases() -> list[dict]:
    from ase.eos import EquationOfState
    from pymatgen.analysis.eos import BirchMurnaghan, Murnaghan, Vinet

    classes = {
        "birchmurnaghan": BirchMurnaghan,
        "vinet": Vinet,
        "murnaghan": Murnaghan,
    }
    volumes = [18.0 + 0.4 * step for step in range(11)]
    cases = []
    for name, formula in FORMULAS.items():
        energies = [
            formula(volume, *TRUTH) + 1e-4 * math.sin(step)
            for step, volume in enumerate(volumes)
        ]
        pymatgen_eos = classes[name](volumes, energies)
        pymatgen_eos.fit()
        pymatgen_parameters = [float(value) for value in pymatgen_eos.eos_params]
        ase = EquationOfState(volumes, energies, eos=name)
        ase.fit(warn=False)
        ase_parameters = [float(value) for value in ase.eos_parameters]
        cases.append(
            {
                "name": name,
                "volumes": volumes,
                "energies": energies,
                "pymatgen": {
                    "v0": pymatgen_parameters[3],
                    "e0": pymatgen_parameters[0],
                    "b0_gpa": pymatgen_parameters[1] * 160.2176634,
                    "b0_prime": pymatgen_parameters[2],
                },
                "ase": {
                    "v0": ase_parameters[3],
                    "e0": ase_parameters[0],
                    "b0_gpa": ase_parameters[1] * 160.2176634,
                    "b0_prime": ase_parameters[2],
                },
            }
        )
    return cases


def hull_cases() -> list[dict]:
    from pymatgen.analysis.phase_diagram import PDEntry, PhaseDiagram
    from pymatgen.core import Composition

    entries = [
        ("A", {"A": 1.0}, 0.0),
        ("B", {"B": 1.0}, 0.0),
        ("A2B", {"A": 2.0, "B": 1.0}, -1.2),
        ("AB", {"A": 1.0, "B": 1.0}, -1.0),
        ("A3B", {"A": 3.0, "B": 1.0}, -0.8),
        ("AB3", {"A": 1.0, "B": 3.0}, -0.7),
    ]
    pd_entries = [
        PDEntry(Composition(composition), energy, name=name)
        for name, composition, energy in entries
    ]
    diagram = PhaseDiagram(pd_entries)
    cases = []
    for name, composition, energy in entries:
        entry = next(item for item in pd_entries if item.name == name)
        decomposition = diagram.get_decomposition(Composition(composition))
        cases.append(
            {
                "name": name,
                "composition": composition,
                "energy": energy,
                "energy_above_hull": float(diagram.get_e_above_hull(entry)),
                "decomposition": [
                    {"name": product.name, "fraction": float(amount)}
                    for product, amount in decomposition.items()
                ],
            }
        )
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/core/eos_hull.py",
        command="python scripts/reference/core/eos_hull.py",
        inputs=[],
        tool_versions=common.versions("pymatgen", "ase"),
        tolerances=TOLERANCES,
        cases=[],
    )
    document["eos"] = eos_cases()
    document["hull"] = hull_cases()
    return common.finish("core", "eos_hull", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
