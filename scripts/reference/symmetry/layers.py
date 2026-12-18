"""Layer groups and representative layers against pyxtal (Task 24.3.7).

Pyxtal stores the 80 layer groups with their general-position operations and
Wyckoff labels. The fixture also records the detected group of graphene, h-BN
and a 1H-MoS2 monolayer model; the Rust consumer compares the operations up
to the three documented origin/setting aliases and rebuilds a generic layer
for every group to exercise the detector.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
from pyxtal.symmetry import Group

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = {
    "graphene": "tests/corpus/simple/graphene.cif",
    "hbn": "tests/reference/symmetry/layers/hbn.cif",
    "mos2": "tests/reference/symmetry/layers/mos2.cif",
}
EXPECTED = {"graphene": 80, "hbn": 78, "mos2": 72}
ALIASES = {52, 62, 64}
TOLERANCES = {"symbol_exact": 0.5, "operation_exact": 0.5, "wyckoff_exact": 0.5}


def normalize(label: str) -> str:
    return label.replace(" ", "").replace("_", "").lower()


def operation_key(rotation, translation) -> dict:
    return {
        "rotation": [int(round(value)) for value in np.asarray(rotation).reshape(-1)],
        "translation": [round(float(value) % 1.0, 8) for value in translation],
    }


def wyckoff_label(label: str) -> tuple[int, str]:
    match = re.fullmatch(r"(\d+)([a-z][0-9]*)", label.strip().lower())
    if not match:
        raise SystemExit(f"unexpected Wyckoff label {label!r}")
    return int(match.group(1)), match.group(2)


def build() -> tuple[list[dict], list[Path]]:
    cases = []
    for number in range(1, 81):
        group = Group(number, dim=2)
        operations = [operation_key(op.rotation_matrix, op.translation_vector) for op in group.wyckoffs[0]]
        wyckoffs = []
        for label in group.get_wp_list():
            multiplicity, letter = wyckoff_label(label)
            wyckoffs.append({"multiplicity": multiplicity, "letter": letter})
        cases.append(
            {
                "number": number,
                "symbol": normalize(group.symbol),
                "lattice_type": group.lattice_type,
                "operations": operations,
                "wyckoffs": wyckoffs,
                "operation_alias": number in ALIASES,
            }
        )
    inputs = []
    structures = []
    for name, relative in FILES.items():
        path = common.ROOT / relative
        inputs.append(path)
        number = EXPECTED[name]
        symbol = normalize(Group(number, dim=2).symbol)
        structures.append(
            {
                "name": name,
                "file": relative,
                "number": number,
                "symbol": symbol,
            }
        )
    return cases + [{"structures": structures}], inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/symmetry/layers.py",
        command="python scripts/reference/symmetry/layers.py",
        inputs=inputs,
        tool_versions=common.versions("pyxtal", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("symmetry", "layers", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
