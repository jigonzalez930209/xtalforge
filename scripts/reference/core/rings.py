"""RDKit SSSR rings and IZA channel sizes (Task 24.2.8).

RDKit supplies the molecule SSSR after `DetermineBonds`. The zeolite rows
record the IZA channel ring size; the corpus CIFs are simplified, so the full
small-ring sets are recorded as a documented deviation in the algorithm page.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MOLECULES = [
    "water",
    "methane",
    "benzene",
    "cyclohexane",
    "h2o2",
    "allene",
    "bdc",
    "btc",
    "porphine",
]
ZEOLITES = {"MFI": 10, "LTA": 8, "FAU": 12, "SOD": 6}
TOLERANCES = {"ring_atom_set_differences": 0.5, "channel_size_exact": 0.5}


def rdkit_rings(path: Path) -> list[list[int]]:
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    molecule = Chem.MolFromXYZFile(str(path))
    if molecule is None:
        raise RuntimeError(f"RDKit cannot read {path}")
    rdDetermineBonds.DetermineBonds(molecule, charge=0)
    return sorted(
        [sorted(int(atom) for atom in ring) for ring in Chem.GetSymmSSSR(molecule)]
    )


def build() -> tuple[list[dict], list[Path]]:
    cases = []
    inputs = []
    for name in MOLECULES:
        path = common.ROOT / "tests" / "materials" / "molecules" / f"{name}.xyz"
        inputs.append(path)
        cases.append(
            {
                "name": name,
                "file": path.relative_to(common.ROOT).as_posix(),
                "kind": "molecule",
                "rings": rdkit_rings(path),
            }
        )
    for name, channel in ZEOLITES.items():
        path = common.ROOT / "tests" / "corpus" / "simple" / f"{name}.cif"
        inputs.append(path)
        cases.append(
            {
                "name": name,
                "file": path.relative_to(common.ROOT).as_posix(),
                "kind": "zeolite",
                "channel_size": channel,
            }
        )
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/core/rings.py",
        command="python scripts/reference/core/rings.py",
        inputs=inputs,
        tool_versions=common.versions("rdkit"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "rings", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
