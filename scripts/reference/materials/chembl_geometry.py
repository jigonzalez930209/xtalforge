"""Streaming ETKDG+MMFF geometry campaign on the ChemBL set (Task 24.11.16)."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

SMILES = common.ROOT / "tests/reference/materials/smiles_chembl_1k.json"
OUTPUT = common.ROOT / "tests/reference/materials/chembl_geometry.json"
BOND_TOLERANCE = 0.05
ANGLE_TOLERANCE = 5.0
MAX_ATOMS = 200
TOLERANCES = {"bond_angstrom": BOND_TOLERANCE, "angle_degree": ANGLE_TOLERANCE}


def angle(points: np.ndarray, center: int, first: int, second: int) -> float:
    u = points[first] - points[center]
    v = points[second] - points[center]
    cosine = float(np.dot(u, v) / (np.linalg.norm(u) * np.linalg.norm(v)))
    return math.degrees(math.acos(max(-1.0, min(1.0, cosine))))


def compare(reference: np.ndarray, actual: np.ndarray, bonds: list[tuple[int, int]]) -> tuple[float, float]:
    worst_bond = 0.0
    for first, second in bonds:
        worst_bond = max(
            worst_bond,
            abs(
                np.linalg.norm(reference[first] - reference[second])
                - np.linalg.norm(actual[first] - actual[second])
            ),
        )
    neighbours: dict[int, list[int]] = {}
    for first, second in bonds:
        neighbours.setdefault(first, []).append(second)
        neighbours.setdefault(second, []).append(first)
    worst_angle = 0.0
    for center, around in neighbours.items():
        for index in range(len(around)):
            for other in range(index + 1, len(around)):
                worst_angle = max(
                    worst_angle,
                    abs(
                        angle(reference, center, around[index], around[other])
                        - angle(actual, center, around[index], around[other])
                    ),
                )
    return worst_bond, worst_angle


def case(smiles: str) -> dict:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem

    RDLogger.DisableLog("rdApp.*")
    import xtalforge

    entry = {
        "smiles": smiles,
        "atoms": 0,
        "status": "ok",
        "bond_error": None,
        "angle_error": None,
        "passed": False,
    }
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None:
        entry["status"] = "rdkit_failed"
        return entry
    molecule = Chem.AddHs(molecule)
    entry["atoms"] = int(molecule.GetNumAtoms())
    if molecule.GetNumAtoms() > MAX_ATOMS:
        entry["status"] = "skipped_large"
        return entry
    params = AllChem.ETKDGv3()
    params.randomSeed = 7
    params.useRandomCoords = True
    if AllChem.EmbedMolecule(molecule, params) != 0:
        entry["status"] = "embed_failed"
        return entry
    if AllChem.MMFFOptimizeMolecule(molecule, maxIters=200) < 0:
        entry["status"] = "mmff_failed"
        return entry
    heavy = Chem.RemoveHs(molecule)
    conformer = heavy.GetConformer()
    reference = np.array(
        [
            [
                conformer.GetAtomPosition(index).x,
                conformer.GetAtomPosition(index).y,
                conformer.GetAtomPosition(index).z,
            ]
            for index in range(heavy.GetNumAtoms())
        ]
    )
    bonds = [
        (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()) for bond in heavy.GetBonds()
    ]
    try:
        document = xtalforge.molecule_from_smiles(smiles)
    except Exception:  # noqa: BLE001 - the campaign records the failure
        entry["status"] = "xtalforge_failed"
        return entry
    actual = np.array(document["p1"]["cart"])
    if len(actual) != len(reference):
        entry["status"] = "count_mismatch"
        return entry
    bond_error, angle_error = compare(reference, actual, bonds)
    entry["bond_error"] = float(bond_error)
    entry["angle_error"] = float(angle_error)
    entry["passed"] = bool(
        bond_error <= BOND_TOLERANCE and angle_error <= ANGLE_TOLERANCE
    )
    return entry


def summarise(cases: list[dict]) -> dict:
    summary = {
        "total": len(cases),
        "ok": sum(entry["status"] == "ok" for entry in cases),
        "passed": sum(bool(entry["passed"]) for entry in cases),
        "skipped_large": sum(entry["status"] == "skipped_large" for entry in cases),
        "embed_failed": sum(entry["status"] == "embed_failed" for entry in cases),
        "xtalforge_failed": sum(entry["status"] == "xtalforge_failed" for entry in cases),
        "other_failed": sum(
            entry["status"] not in ("ok", "skipped_large", "embed_failed", "xtalforge_failed")
            for entry in cases
        ),
    }
    if summary["ok"]:
        summary["pass_rate"] = summary["passed"] / summary["ok"]
    else:
        summary["pass_rate"] = 0.0
    return summary


def document(cases: list[dict]) -> dict:
    return {
        "schema_version": 1,
        "generator": "scripts/reference/materials/chembl_geometry.py",
        "source": "ChemBL 1,000-molecule set, ETKDGv3 + MMFF94",
        "tool_versions": common.versions("rdkit", "xtalforge"),
        "tolerances": TOLERANCES,
        "summary": summarise(cases),
        "cases": cases,
    }


def campaign(limit: int | None, start: int) -> dict:
    source = json.loads(SMILES.read_text())
    smiles = [case["smiles"] for case in source["cases"]]
    if limit is not None:
        smiles = smiles[:limit]
    cases: list[dict] = []
    for index, value in enumerate(smiles):
        if index < start:
            continue
        cases.append(case(value))
        OUTPUT.write_text(json.dumps(document(cases), indent=1) + "\n")
    return document(cases)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--limit", type=int, default=None)
    parser.add_argument("--start", type=int, default=0)
    arguments = parser.parse_args()
    document_data = campaign(arguments.limit, arguments.start)
    if arguments.check:
        if json.loads(OUTPUT.read_text()) != document_data:
            print(f"stale {OUTPUT}")
            return 1
        print(f"ok {OUTPUT}")
        return 0
    OUTPUT.write_text(json.dumps(document_data, indent=1) + "\n")
    print(f"wrote {OUTPUT} ({document_data['summary']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
