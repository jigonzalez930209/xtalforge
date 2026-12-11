"""Symmetrically distinct Miller indices from pymatgen (Task 24.6.1)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MATERIALS = ["Si.cif", "Cu.cif", "Fe.cif"]


def material_path(name: str) -> Path:
    path = common.ROOT / "tests" / "corpus" / "simple" / name
    if not path.is_file():
        path = common.ROOT / "tests" / "materials" / name.lower()
    return path
MAX_INDEX = 3
TOLERANCES = {"d_spacing_A": 1e-9, "count_exact": 0.5}


def case_for(name: str) -> dict:
    from pymatgen.core import Structure
    from pymatgen.core.surface import get_symmetrically_distinct_miller_indices

    path = material_path(name)
    structure = Structure.from_file(str(path))
    indices = get_symmetrically_distinct_miller_indices(structure, MAX_INDEX)
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "max_index": MAX_INDEX,
        "indices": [[int(value) for value in hkl] for hkl in indices],
        "d_spacings": [float(structure.lattice.d_hkl(hkl)) for hkl in indices],
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(name) for name in MATERIALS]
    inputs = [material_path(name) for name in MATERIALS]
    document = common.envelope(
        generator="scripts/reference/core/miller.py",
        command="python scripts/reference/core/miller.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "miller", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
