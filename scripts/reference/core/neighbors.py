"""Periodic neighbor reference from ASE and matscipy (Task 24.2.7).

For the simple corpus materials, record the P1 atoms and every pair within
3, 5 and 8 Angstrom from ASE's `neighbor_list`, including the lattice image,
and the matching matscipy pair sets.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = [
    common.ROOT / "tests" / "corpus" / "simple" / name
    for name in ("Si.cif", "NaCl.cif", "TiO2.cif", "quartz.cif", "graphite.cif", "Al2O3.cif", "CaF2.cif", "Cu.cif")
]
CUTOFFS = [3.0, 5.0, 8.0]
TOLERANCES = {"distance_A": 5e-4, "position_A": 1e-3}


def case_for(path: Path) -> dict:
    import ase
    import ase.neighborlist
    from matscipy.neighbours import neighbour_list
    from pymatgen.core import Structure

    structure = Structure.from_file(str(path))
    atoms = ase.Atoms(
        symbols=[site.specie.symbol for site in structure],
        scaled_positions=structure.frac_coords,
        cell=structure.lattice.matrix,
        pbc=True,
    )
    cuts = []
    for cutoff in CUTOFFS:
        first, second, offsets, distances = ase.neighborlist.neighbor_list(
            "ijSd", atoms, cutoff
        )
        pairs = []
        for i, j, offset, distance in zip(first, second, offsets, distances):
            pairs.append(
                {
                    "i": int(i),
                    "j": int(j),
                    "image": [int(value) for value in offset],
                    "distance": float(distance),
                }
            )
        first, second, offsets = neighbour_list("ijS", atoms, cutoff)
        matscipy_pairs = [
            {
                "i": int(i),
                "j": int(j),
                "image": [int(value) for value in offset],
            }
            for i, j, offset in zip(first, second, offsets)
        ]
        cuts.append({"cutoff": cutoff, "pairs": pairs, "matscipy": matscipy_pairs})
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "cell": [[float(value) for value in row] for row in structure.lattice.matrix],
        "atoms": [
            {
                "element": site.specie.symbol,
                "frac": [float(value) for value in site.frac_coords],
            }
            for site in structure
        ],
        "cutoffs": cuts,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(path) for path in FILES]
    document = common.envelope(
        generator="scripts/reference/core/neighbors.py",
        command="python scripts/reference/core/neighbors.py",
        inputs=FILES,
        tool_versions=common.versions("ase", "matscipy", "pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "neighbors", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
