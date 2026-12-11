"""Distorted CsCl cells for subgroup-lowering checks (Task 24.3.4).

The parent CsCl cell is strained to tetragonal, orthorhombic, monoclinic and
triclinic cells. spglib records the expected group of each variant; the Rust
test asks ``lower_to_subgroup`` for that group and confirms that the result is
detected as the same group.
"""

from __future__ import annotations

import argparse
import io
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

BASE = "tests/corpus/simple/CsCl.cif"
DIRECTORY = common.ROOT / "tests" / "reference" / "symmetry" / "lowering"
VARIANTS = {
    "tetragonal": {
        "a": "4.1",
        "b": "4.1",
        "c": "4.3",
        "alpha": "90",
        "beta": "90",
        "gamma": "90",
    },
    "orthorhombic": {
        "a": "4.1",
        "b": "4.2",
        "c": "4.3",
        "alpha": "90",
        "beta": "90",
        "gamma": "90",
    },
    "monoclinic": {
        "a": "4.1",
        "b": "4.2",
        "c": "4.3",
        "alpha": "90",
        "beta": "91",
        "gamma": "90",
    },
    "triclinic": {
        "a": "4.1",
        "b": "4.2",
        "c": "4.3",
        "alpha": "89",
        "beta": "91",
        "gamma": "92",
    },
}
TOLERANCES = {"symprec_A": 1e-3, "number_exact": 0.5}


def variant_text(parameters: dict[str, str]) -> str:
    text = (common.ROOT / BASE).read_text()
    for key, value in parameters.items():
        field = "length" if key in {"a", "b", "c"} else "angle"
        pattern = rf"(_cell_{field}_{key}\s+)[0-9.]+"
        text = re.sub(pattern, rf"\g<1>{value}", text)
    return text


def build() -> tuple[list[dict], dict[str, str]]:
    import ase.io
    import numpy as np
    import spglib

    texts = {name: variant_text(parameters) for name, parameters in VARIANTS.items()}
    cases = []
    for name, text in texts.items():
        atoms = ase.io.read(io.StringIO(text), format="cif")
        cell = (
            np.array(atoms.cell),
            atoms.get_scaled_positions(wrap=True),
            atoms.get_atomic_numbers(),
        )
        dataset = spglib.get_symmetry_dataset(cell, symprec=1e-3)
        cases.append(
            {
                "name": name,
                "file": f"tests/reference/symmetry/lowering/{name}.cif",
                "number": int(dataset.number),
                "hall_number": int(dataset.hall_number),
            }
        )
    return cases, texts


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, texts = build()
    status = 0
    for name, text in texts.items():
        path = DIRECTORY / f"{name}.cif"
        if arguments.check:
            if not path.is_file() or path.read_text() != text:
                print(f"reference drift: {path.relative_to(common.ROOT)}", file=sys.stderr)
                status = 1
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
    document = common.envelope(
        generator="scripts/reference/symmetry/lowering.py",
        command="python scripts/reference/symmetry/lowering.py",
        inputs=[BASE],
        tool_versions=common.versions("spglib", "ase", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    finished = common.finish("symmetry", "lowering", document, check=arguments.check)
    return status or finished


if __name__ == "__main__":
    raise SystemExit(main())
