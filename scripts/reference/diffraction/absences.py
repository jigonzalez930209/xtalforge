"""Extinction classes from cctbx systematic absences (Task 24.5.4).

For each crystal system the fixture stores the partition of its space groups
into extinction classes: groups with the same systematic-absence signature on
the -3..3 probe grid. The partition is independent of the chosen setting, so
it can be compared with xtalforge's `extinction_classes` without aligning
Hall settings.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

from cctbx import sgtbx  # noqa: E402

SYSTEMS = {
    "monoclinic": range(3, 16),
    "orthorhombic": range(16, 75),
    "tetragonal": range(75, 143),
    "hexagonal": range(143, 195),
    "cubic": range(195, 231),
}
TOLERANCES = {"classes_exact": 0.5}


def signature(number: int) -> str:
    group = sgtbx.space_group_info(number=number).group()
    bits = []
    for h in range(-4, 5):
        for k in range(-4, 5):
            for l in range(-4, 5):
                if (h, k, l) == (0, 0, 0):
                    continue
                bits.append("0" if group.is_sys_absent((h, k, l)) else "1")
    return "".join(bits)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = []
    for name, numbers in SYSTEMS.items():
        classes: dict[str, list[int]] = {}
        for number in numbers:
            classes.setdefault(signature(number), []).append(number)
        cases.append(
            {
                "system": name,
                "classes": sorted(classes.values()),
            }
        )
    document = common.envelope(
        generator="scripts/reference/diffraction/absences.py",
        command="python scripts/reference/diffraction/absences.py",
        inputs=[],
        tool_versions=common.versions("cctbx-base"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "absences", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
