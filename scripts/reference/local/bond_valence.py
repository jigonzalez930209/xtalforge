"""Bond-valence sums and oxidation states from pymatgen (Task 24.4.3).

Every catalogue source CIF is parsed into its full cell, the per-site bond
valence sum is computed with pymatgen's O'Keefe/Brese parameters at 5 A and
scale 1.0, and ``BVAnalyzer(symm_tol=0.1)`` records the oxidation states when
pymatgen finds a charge-neutral assignment. The latter fails for some organic
and elemental cells; those cases keep ``states: null`` and only the BVS is
compared.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from pymatgen.analysis.bond_valence import BVAnalyzer, calculate_bv_sum
from pymatgen.core import Structure

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

VARIANTS = common.ROOT / "tests" / "reference" / "materials" / "variants.json"
TOLERANCES = {"bvs_vu": 1e-4, "site_states": 0.5}
CUTOFF = 5.0
SCALE = 1.0


def source_files() -> list[tuple[str, Path]]:
    cases = json.loads(VARIANTS.read_text())["cases"]
    return [
        (case["slug"], common.ROOT / case["file"])
        for case in cases
        if case["kind"] == "source"
    ]


def element(site) -> str:
    specie = site.specie
    return specie.symbol if hasattr(specie, "symbol") else str(specie)


def material(slug: str, path: Path) -> dict:
    structure = Structure.from_file(path)
    bvs = [
        calculate_bv_sum(site, structure.get_neighbors(site, CUTOFF), SCALE)
        for site in structure
    ]
    try:
        analyzer = BVAnalyzer(
            symm_tol=0.1,
            max_radius=CUTOFF,
            distance_scale_factor=SCALE,
        )
        states = analyzer.get_valences(structure)
        error = None
    except (ValueError, KeyError) as failure:
        states = None
        error = str(failure)[:200]
    return {
        "slug": slug,
        "file": path.relative_to(common.ROOT).as_posix(),
        "lattice": [[float(value) for value in row] for row in structure.lattice.matrix],
        "sites": [
            {
                "element": element(site),
                "frac": [float(value) for value in structure.frac_coords[index]],
                "bvs": float(bvs[index]),
            }
            for index, site in enumerate(structure)
        ],
        "states": states,
        "states_error": error,
    }


def build() -> tuple[dict, list[Path]]:
    materials = []
    inputs = []
    for slug, path in source_files():
        materials.append(material(slug, path))
        inputs.append(path)
    return {"materials": materials}, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/local/bond_valence.py",
        command="python scripts/reference/local/bond_valence.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=[cases],
    )
    return common.finish("local", "bond_valence", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
