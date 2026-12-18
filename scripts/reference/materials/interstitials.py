"""Voronoi interstitial sites from pymatgen-analysis-defects (Task 24.6.11)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = ["si", "nacl", "mg", "fe", "zno", "diamond", "rutile", "quartz"]
TOLERANCES = {"position_A": 1e-2}


def case_for(name: str) -> dict:
    from pymatgen.analysis.defects.generators import VoronoiInterstitialGenerator
    from pymatgen.core import Structure

    path = common.ROOT / "tests" / "materials" / f"{name}.cif"
    structure = Structure.from_file(str(path))
    defects = list(VoronoiInterstitialGenerator().generate(structure, "H"))
    positions = []
    for defect in defects:
        site = defect.defect_structure[defect.defect_site_index]
        positions.append([float(value) % 1.0 for value in site.frac_coords])
    positions.sort()
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "species": "H",
        "n_sites": len(positions),
        "positions": positions,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(name) for name in FILES]
    document = common.envelope(
        generator="scripts/reference/materials/interstitials.py",
        command="python scripts/reference/materials/interstitials.py",
        inputs=[common.ROOT / "tests" / "materials" / f"{name}.cif" for name in FILES],
        tool_versions=common.versions("pymatgen-analysis-defects", "pymatgen"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "interstitials", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
