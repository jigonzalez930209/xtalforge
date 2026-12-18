"""Periodic crystal graphs from pymatgen (Task 24.13.1)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = ["si", "nacl", "rutile", "zno", "quartz"]
CUTOFF = 5.0
TOLERANCES = {"distance_A": 1e-9}


def case_for(name: str) -> dict:
    from pymatgen.core import Structure

    import xtalforge

    path = common.ROOT / "tests" / "materials" / f"{name}.cif"
    text = path.read_text(encoding="utf-8")
    document = xtalforge.read_structure(text, "cif")
    p1 = document["p1"]
    structure = Structure(
        lattice=document["lattice"]["matrix"],
        species=p1["elements"],
        coords=p1["frac"],
        coords_are_cartesian=False,
    )
    edges = []
    for index, site in enumerate(structure):
        for neighbor in structure.get_all_neighbors(CUTOFF)[index]:
            edges.append(
                {
                    "from": [site.species.elements[0].symbol, [float(value) % 1.0 for value in site.frac_coords]],
                    "to": [
                        neighbor.species.elements[0].symbol,
                        [float(value) % 1.0 for value in neighbor.frac_coords],
                    ],
                    "image": [int(value) for value in neighbor.image],
                    "distance": float(neighbor.nn_distance),
                }
            )
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "cutoff": CUTOFF,
        "n_edges": len(edges),
        "edges": edges,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(name) for name in FILES]
    document = common.envelope(
        generator="scripts/reference/materials/graphs.py",
        command="python scripts/reference/materials/graphs.py",
        inputs=[common.ROOT / "tests" / "materials" / f"{name}.cif" for name in FILES],
        tool_versions=common.versions("pymatgen", "xtalforge"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "graphs", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
