"""Adsorption sites from pymatgen AdsorbateSiteFinder (Task 24.6.10)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CASES = [
    ("fcc111", "cu.cif", (1, 1, 1)),
    ("fcc100", "cu.cif", (1, 0, 0)),
    ("hcp0001", "mg.cif", (0, 0, 1)),
    ("bcc110", "fe.cif", (1, 1, 0)),
    ("rutile110", "rutile.cif", (1, 1, 0)),
]
TOLERANCES = {"position_A": 1e-3}


def case_for(name: str, filename: str, hkl: tuple[int, int, int]) -> dict:
    from pymatgen.analysis.adsorption import AdsorbateSiteFinder
    from pymatgen.core import Structure
    from pymatgen.core.surface import SlabGenerator

    path = common.ROOT / "tests" / "materials" / filename
    bulk = Structure.from_file(str(path))
    generator = SlabGenerator(
        bulk,
        hkl,
        8.0,
        10.0,
        lll_reduce=False,
        center_slab=True,
        primitive=False,
    )
    slab = generator.get_slabs(filter_out_sym_slabs=False)[0]
    sites = AdsorbateSiteFinder(slab).find_adsorption_sites()
    def coordinates(kind: str) -> list[list[float]]:
        return sorted(
            [float(value) for value in position] for position in sites[kind]
        )

    return {
        "name": name,
        "file": path.relative_to(common.ROOT).as_posix(),
        "hkl": list(hkl),
        "slab": {
            "matrix": [
                [float(value) for value in row] for row in slab.lattice.matrix
            ],
            "sites": [
                {
                    "element": site.species.elements[0].symbol,
                    "frac": [float(value) for value in site.frac_coords],
                }
                for site in slab
            ],
        },
        "sites": {
            "top": coordinates("ontop"),
            "bridge": coordinates("bridge"),
            "hollow": coordinates("hollow"),
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(name, filename, hkl) for name, filename, hkl in CASES]
    inputs = sorted(
        {common.ROOT / "tests" / "materials" / filename for _, filename, _ in CASES}
    )
    document = common.envelope(
        generator="scripts/reference/materials/adsorption.py",
        command="python scripts/reference/materials/adsorption.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen", "scipy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "adsorption", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
