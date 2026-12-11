"""Space-group Wyckoff tables and reflection absences from cctbx (Task 24.3.8).

For every Hall setting the fixture records the cctbx wyckoff_table (letter,
multiplicity, point-group type and simplified special position) and a
systematic-absence signature on a small hkl probe grid. The signature is the
exact reflection-condition table on that grid; the human-readable ITA strings
are not reconstructed.
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

from cctbx import sgtbx

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

HALLS = common.ROOT / "tests/reference/symmetry/hall_operations.json"
TRIAL_POINTS = [[0.137, 0.281, 0.419], [0.217, 0.353, 0.071]]
PROBE = [
    [h, k, l]
    for h in range(-2, 3)
    for k in range(-2, 3)
    for l in range(-2, 3)
    if (h, k, l) != (0, 0, 0)
]
TOLERANCES = {"site_symmetry_exact": 0.5, "absence_exact": 0.5}


def normalize(text: str) -> str:
    return text.replace(" ", "").replace("_", "")


def absent(operations, hkl) -> bool:
    for point in TRIAL_POINTS:
        total = 0.0 + 0.0j
        for operation in operations:
            rotation = operation.r().as_double()
            translation = operation.t().as_double()
            image = [
                rotation[0] * point[0]
                + rotation[1] * point[1]
                + rotation[2] * point[2]
                + translation[0],
                rotation[3] * point[0]
                + rotation[4] * point[1]
                + rotation[5] * point[2]
                + translation[1],
                rotation[6] * point[0]
                + rotation[7] * point[1]
                + rotation[8] * point[2]
                + translation[2],
            ]
            phase = 2 * math.pi * sum(h * value for h, value in zip(hkl, image))
            total += complex(math.cos(phase), math.sin(phase))
        if abs(total) / len(operations) > 1e-6:
            return False
    return True


def build() -> list[dict]:
    halls = json.loads(HALLS.read_text())["cases"]
    cases = []
    for hall in halls:
        hall_number = int(hall["hall_number"])
        group = sgtbx.space_group(hall_symbol=hall["hall_symbol"])
        info = sgtbx.space_group_info(group=group)
        table = info.wyckoff_table()
        positions = []
        for index in range(table.size()):
            position = table.position(index)
            positions.append(
                {
                    "letter": str(position.letter()),
                    "multiplicity": int(position.multiplicity()),
                    "site_symmetry": normalize(str(position.point_group_type())),
                    "coordinates": normalize(str(position.special_op_simplified())),
                }
            )
        operations = list(group)
        signature = ["1" if absent(operations, hkl) else "0" for hkl in PROBE]
        cases.append(
            {
                "hall_number": hall_number,
                "number": int(info.type().number()),
                "international": hall["international"],
                "wyckoffs": positions,
                "probe": PROBE,
                "absences": "".join(signature),
            }
        )
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/symmetry/spacegroup_catalogue.py",
        command="python scripts/reference/symmetry/spacegroup_catalogue.py",
        inputs=[HALLS],
        tool_versions=common.versions("cctbx-base"),
        tolerances=TOLERANCES,
        cases=build(),
    )
    return common.finish(
        "symmetry", "spacegroup_catalogue", document, check=arguments.check
    )


if __name__ == "__main__":
    raise SystemExit(main())
