"""Symmetrically distinct Miller indices from pymatgen (Task 24.6.1)."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MATERIALS_JSON = common.ROOT / "tests" / "materials" / "materials.json"
MAX_INDEX = 3
TOLERANCES = {"d_spacing_A": 1e-9}


def material_paths() -> list[Path]:
    document = json.loads(MATERIALS_JSON.read_text())
    return sorted(
        (common.ROOT / material["file"] for material in document["materials"]),
        key=lambda path: path.as_posix(),
    )


def case_for(path: Path) -> dict:
    from pymatgen.core import Structure
    from pymatgen.core.surface import get_symmetrically_distinct_miller_indices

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
    paths = material_paths()
    cases = [case_for(path) for path in paths]
    document = common.envelope(
        generator="scripts/reference/core/miller.py",
        command="python scripts/reference/core/miller.py",
        inputs=[MATERIALS_JSON, *paths],
        tool_versions=common.versions("pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "miller", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
