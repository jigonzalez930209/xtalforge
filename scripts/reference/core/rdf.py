"""Radial distribution function reference from ASE (Task 24.4.5).

ASE `get_rdf` on the same cell with a bin width of 0.1 A and r_max chosen
below half the shortest cell height.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MATERIALS = ["Si.cif", "NaCl.cif", "TiO2.cif", "quartz.cif", "graphite.cif", "Cu.cif"]
BIN_WIDTH = 0.1
TOLERANCES = {"rdf_absolute": 5e-3}


def case_for(name: str) -> dict:
    import ase
    import ase.neighborlist
    from ase.geometry.rdf import get_rdf
    from pymatgen.core import Structure

    path = common.ROOT / "tests" / "corpus" / "simple" / name
    structure = Structure.from_file(str(path))
    structure.make_supercell([2, 2, 2])
    atoms = ase.Atoms(
        symbols=[site.specie.symbol for site in structure],
        scaled_positions=structure.frac_coords,
        cell=structure.lattice.matrix,
        pbc=True,
    )
    lengths = sorted(atoms.cell.lengths())
    bins = int((lengths[0] / 2.0 * 0.8) / BIN_WIDTH)
    r_max = bins * BIN_WIDTH
    rdf, r = get_rdf(atoms, r_max, bins)
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "r_max": r_max,
        "bin_width": BIN_WIDTH,
        "supercell": [2, 2, 2],
        "r": [float(value) for value in r],
        "rdf": [float(value) for value in rdf],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(name) for name in MATERIALS]
    inputs = [common.ROOT / "tests" / "corpus" / "simple" / name for name in MATERIALS]
    document = common.envelope(
        generator="scripts/reference/core/rdf.py",
        command="python scripts/reference/core/rdf.py",
        inputs=inputs,
        tool_versions=common.versions("ase", "pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "rdf", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
