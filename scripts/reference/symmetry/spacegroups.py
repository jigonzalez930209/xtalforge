"""Space-group catalogue reference from spglib (Task 24.3.8).

One case per Hall setting (1-530): number, international short symbol, Hall
symbol, choice, point group and the exact operation list.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402


def key(translation):
    return [round(float(value) % 1.0, 9) for value in translation]


def build() -> list[dict]:
    import spglib

    cases = []
    for hall in range(1, 531):
        kind = spglib.get_spacegroup_type(hall)
        operations = spglib.get_symmetry_from_database(hall)
        if kind is None or operations is None:
            continue
        cases.append(
            {
                "hall_number": hall,
                "number": int(kind.number),
                "international": str(kind.international_short),
                "international_full": str(kind.international_full),
                "hall_symbol": str(kind.hall_symbol),
                "choice": str(kind.choice),
                "pointgroup": str(kind.pointgroup_international),
                "operations": [
                    {
                        "rotation": [int(value) for value in rotation.flatten()],
                        "translation": key(translation),
                    }
                    for rotation, translation in zip(
                        operations["rotations"], operations["translations"]
                    )
                ],
            }
        )
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/symmetry/spacegroups.py",
        command="python scripts/reference/symmetry/spacegroups.py",
        inputs=[],
        tool_versions=common.versions("spglib"),
        tolerances={"translation_absolute": 1e-9, "operation_count_exact": 0.5},
        cases=build(),
    )
    return common.finish("symmetry", "hall_operations", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
