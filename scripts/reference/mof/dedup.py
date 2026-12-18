"""pymatgen StructureMatcher deduplication classes on the CoRE MOF subset (Task 24.8.7)."""

from __future__ import annotations

import argparse
import glob
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CORE_MOF = common.ROOT / "tests" / "external" / "core_mof"
DUPLICATES = [
    {"index": 0, "shift": [0.13, 0.27, 0.41]},
    {"index": 1, "shift": [0.31, 0.11, 0.47]},
]
TOLERANCES = {"groups_exact": 0.5}


def case() -> dict:
    from pymatgen.analysis.structure_matcher import StructureMatcher
    from pymatgen.core import Structure

    files = sorted(CORE_MOF.glob("*.cif"))
    structures = [Structure.from_file(path) for path in files]
    for duplicate in DUPLICATES:
        copy = structures[duplicate["index"]].copy()
        copy.translate_sites(
            range(len(copy)), duplicate["shift"], frac_coords=True
        )
        structures.append(copy)
    matcher = StructureMatcher()
    groups = matcher.group_structures(structures)
    partition = sorted(
        sorted(
            next(index for index, item in enumerate(structures) if item is member)
            for member in group
        )
        for group in groups
    )
    return {
        "name": "core-mof-2019-subset",
        "files": [path.relative_to(common.ROOT).as_posix() for path in files],
        "duplicates": DUPLICATES,
        "groups": partition,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    files = sorted(CORE_MOF.glob("*.cif"))
    document = common.envelope(
        generator="scripts/reference/mof/dedup.py",
        command="python scripts/reference/mof/dedup.py",
        inputs=[path for path in files],
        tool_versions=common.versions("pymatgen"),
        tolerances=TOLERANCES,
        cases=[case()],
    )
    return common.finish("mof", "dedup", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
