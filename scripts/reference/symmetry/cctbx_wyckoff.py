"""ITA Wyckoff multiplicities from cctbx (Task 24.3.3).

cctbx is run in isolation because its extension module conflicts with the
spglib/ASE stack on Python 3.14; the main symmetry generator reads this table.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {"multiplicity_exact": 0.5}


def build() -> list[dict]:
    from cctbx import sgtbx

    cases = []
    for number in range(1, 231):
        table = sgtbx.space_group_info(number=number).wyckoff_table()
        cases.append(
            {
                "number": number,
                "multiplicities": {
                    table.position(index).letter(): table.position(index).multiplicity()
                    for index in range(table.size())
                },
            }
        )
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/symmetry/cctbx_wyckoff.py",
        command="python scripts/reference/symmetry/cctbx_wyckoff.py",
        inputs=[],
        tool_versions=common.versions("cctbx-base"),
        tolerances=TOLERANCES,
        cases=build(),
    )
    return common.finish("symmetry", "cctbx_multiplicities", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
