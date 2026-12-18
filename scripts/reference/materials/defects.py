"""Symmetry-distinct site orbits from pymatgen (Task 24.6.3)."""

from __future__ import annotations

import argparse
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = sorted((common.ROOT / "tests" / "materials").glob("*.cif"))
TOLERANCES = {"orbits_exact": 0.5}


def case_for(path: Path) -> dict:
    from pymatgen.core import Structure
    from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

    structure = Structure.from_file(str(path))
    symmetrized = SpacegroupAnalyzer(structure, symprec=1e-3).get_symmetrized_structure()
    counts = Counter()
    for indices in symmetrized.equivalent_indices:
        site = structure[indices[0]]
        counts[site.species.elements[0].symbol] += 1
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "n_orbits": sum(counts.values()),
        "orbits": dict(sorted(counts.items())),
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
        generator="scripts/reference/materials/defects.py",
        command="python scripts/reference/materials/defects.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen", "spglib"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "defects", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
