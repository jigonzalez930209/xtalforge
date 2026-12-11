"""Molecular and tmQM bond references (Task 24.2.8).

Open Babel perceives bonds from the XYZ coordinates; pymatgen
`CovalentBondNN` is the independent molecule oracle. pymatgen has no bond
data for transition metals, so the tmQM metal complexes use Open Babel only;
that limitation is recorded per case.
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
    "ammonia",
    "ethane",
    "benzene",
    "cyclohexane",
    "h2o2",
    "allene",
    "bdc",
    "btc",
    "porphine",
    "sf6",
]
TOLERANCES = {"pair_set_differences": 0.5}


def openbabel_pairs(path: Path) -> list[list[int]]:
    from openbabel import openbabel as ob

    conversion = ob.OBConversion()
    if not conversion.SetInFormat("xyz"):
        raise RuntimeError("Open Babel has no XYZ reader")
    molecule = ob.OBMol()
    if not conversion.ReadFile(molecule, str(path)):
        raise RuntimeError(f"Open Babel cannot read {path}")
    pairs = {
        (min(bond.GetBeginAtomIdx() - 1, bond.GetEndAtomIdx() - 1),
         max(bond.GetBeginAtomIdx() - 1, bond.GetEndAtomIdx() - 1))
        for bond in ob.OBMolBondIter(molecule)
    }
    return sorted([list(pair) for pair in pairs])


def pymatgen_pairs(path: Path) -> list[list[int]] | None:
    from pymatgen.core import Molecule
    from pymatgen.core.local_env import CovalentBondNN

    molecule = Molecule.from_file(str(path))
    try:
        graph = CovalentBondNN().get_bonded_structure(molecule)
    except ValueError:
        return None
    pairs = {
        (min(i, j), max(i, j))
        for i, j, _ in graph.graph.edges(data=True)
    }
    return sorted([list(pair) for pair in pairs])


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
                "openbabel": openbabel_pairs(path),
                "pymatgen": pymatgen_pairs(path),
            }
        )
    for path in sorted((common.ROOT / "tests" / "external" / "tmqm").glob("*.xyz")):
        inputs.append(path)
        cases.append(
            {
                "name": path.stem,
                "file": path.relative_to(common.ROOT).as_posix(),
                "kind": "tmqm",
                "openbabel": openbabel_pairs(path),
                "pymatgen": None,
            }
        )
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    from openbabel import openbabel as ob

    versions = common.versions("pymatgen")
    versions["openbabel"] = ob.OBReleaseVersion()
    document = common.envelope(
        generator="scripts/reference/core/bonds.py",
        command="python scripts/reference/core/bonds.py",
        inputs=inputs,
        tool_versions=versions,
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "bonds", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
