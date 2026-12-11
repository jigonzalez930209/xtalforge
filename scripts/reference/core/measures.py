"""Distances, angles and torsions against ASE and RDKit (Task 24.2.7).

The molecule fixtures keep their atom order across the XYZ reader, ASE and
RDKit, so every value uses the same indices. Torsions are normalized to
``[-180, 180)`` because ASE reports ``[0, 360)`` and RDKit reports a signed
value.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CASES = {
    "water": [("distance", [0, 1]), ("angle", [1, 0, 2])],
    "methane": [("distance", [0, 1]), ("angle", [0, 1, 2]), ("torsion", [0, 1, 2, 3])],
    "ethane": [("distance", [0, 1]), ("angle", [0, 1, 2]), ("torsion", [0, 1, 2, 3])],
    "benzene": [("distance", [0, 1]), ("angle", [0, 1, 2]), ("torsion", [0, 1, 2, 3])],
    "h2o2": [("distance", [0, 1]), ("angle", [2, 0, 1]), ("torsion", [2, 0, 1, 3])],
    "cyclohexane": [
        ("distance", [0, 1]),
        ("angle", [0, 1, 2]),
        ("torsion", [0, 1, 2, 3]),
    ],
    "allene": [("distance", [0, 1]), ("angle", [0, 1, 2]), ("torsion", [0, 1, 2, 3])],
}
TOLERANCES = {
    "distance_A": 1e-9,
    "angle_deg": 1e-9,
    "torsion_deg": 1e-9,
    "near_linear_deg": 1e-7,
}


def normalize_torsion(value: float) -> float:
    return (value + 180.0) % 360.0 - 180.0


def build() -> tuple[list[dict], list[Path]]:
    from ase.io import read
    from rdkit import Chem
    from rdkit.Chem import rdMolTransforms

    cases = []
    inputs = []
    for name, requests in CASES.items():
        path = common.ROOT / "tests" / "materials" / "molecules" / f"{name}.xyz"
        atoms = read(str(path))
        molecule = Chem.MolFromXYZFile(str(path))
        if molecule is None:
            print(f"skip {name}: RDKit cannot read the XYZ", file=sys.stderr)
            continue
        conformer = molecule.GetConformer()
        inputs.append(path)
        for kind, indices in requests:
            if kind == "distance":
                ase_value = float(atoms.get_distance(indices[0], indices[1], mic=False))
                rdkit_value = float(rdMolTransforms.GetBondLength(conformer, *indices))
            elif kind == "angle":
                ase_value = float(atoms.get_angles([tuple(indices)], mic=False)[0])
                rdkit_value = float(rdMolTransforms.GetAngleDeg(conformer, *indices))
            else:
                ase_value = normalize_torsion(
                    float(atoms.get_dihedrals([tuple(indices)], mic=False)[0])
                )
                rdkit_value = float(rdMolTransforms.GetDihedralDeg(conformer, *indices))
            record = {
                "name": name,
                "file": path.relative_to(common.ROOT).as_posix(),
                "kind": kind,
                "indices": indices,
                "ase": ase_value,
                "rdkit": rdkit_value,
            }
            if name == "allene" and kind != "distance":
                record["tolerance_key"] = "near_linear_deg"
            cases.append(record)
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/core/measures.py",
        command="python scripts/reference/core/measures.py",
        inputs=inputs,
        tool_versions=common.versions("ase", "rdkit"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "measures", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
