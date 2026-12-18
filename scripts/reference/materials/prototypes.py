"""Prototype labels and substitution candidates against pymatgen (Task 24.11.7)."""

from __future__ import annotations

import argparse
import json
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

ROOT = common.ROOT
PROTOTYPES = ROOT / "crates" / "xtalforge-generation" / "data" / "prototypes.json"
RADII = ROOT / "crates" / "xtalforge-generation" / "data" / "ionic_radii.json"
TOLERANCES = {"mismatch": 1e-12}
SUBSTITUTION_CASES = {
    "B1": [("Na", 1), ("Cl", -1)],
    "B2": [("Cs", 1), ("Cl", -1)],
    "C1": [("Ca", 2), ("F", -1)],
    "E2_1": [("Ca", 2), ("Ti", 4), ("O", -2)],
}
RADII_TOLERANCES = (0.15, 0.4)


def species(el: str, charge: int) -> str:
    sign = "+" if charge > 0 else "-"
    suffix = sign if abs(charge) == 1 else f"{abs(charge)}{sign}"
    return f"{el}{suffix}"


def parse_species(text: str) -> tuple[str, int]:
    match = re.fullmatch(r"([A-Z][a-z]?)(\d*)([+-])", text)
    if match is None:
        raise ValueError(f"unexpected pymatgen species {text!r}")
    el, count, sign = match.groups()
    number = int(count) if count else 1
    return el, number if sign == "+" else -number


def build_pymatgen_structure(label: str):
    from pymatgen.core import Lattice, Structure

    import xtalforge

    built = xtalforge.build_prototype(label)
    lattice = Lattice(np.asarray(built["lattice"], dtype=float))
    species_list: list[str] = []
    positions: list[list[float]] = []
    for site in built["sites"]:
        start = np.asarray(site["frac"], dtype=float)
        for operation in built["operations"]:
            rotation = np.asarray(operation["rotation"], dtype=float)
            translation = np.asarray(operation["translation"], dtype=float)
            frac = (rotation @ start + translation) % 1.0
            duplicate = any(
                np.allclose((frac - other + 0.5) % 1.0 - 0.5, 0.0, atol=1e-5)
                for other in positions
            )
            if not duplicate:
                species_list.append(site["element"])
                positions.append(frac.tolist())
    return Structure(lattice, species_list, positions, coords_are_cartesian=False)


def prototype_cases() -> list[dict]:
    from pymatgen.analysis.prototypes import AflowPrototypeMatcher

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", DeprecationWarning)
        matcher = AflowPrototypeMatcher()
    library = json.loads(PROTOTYPES.read_text(encoding="utf-8"))["prototypes"]
    cases = []
    for prototype in library:
        label = prototype["label"]
        structure = build_pymatgen_structure(label)
        matches = matcher.get_prototypes(structure) or []
        labels = []
        aflows = []
        for match in matches:
            tags = match.get("tags", {})
            value = tags.get("strukturbericht")
            if value is not None and str(value) not in ("", "None"):
                labels.append(str(value))
            aflow = tags.get("aflow")
            if aflow:
                aflows.append(str(aflow))
        cases.append(
            {
                "kind": "prototype",
                "label": label,
                "name": prototype["name"],
                "space_group": prototype["space_group"],
                "pymatgen_labels": labels,
                "pymatgen_aflow": aflows,
            }
        )
    return cases


def substitution_cases() -> list[dict]:
    from pymatgen.core.structure_prediction.substitution_probability import (
        SubstitutionPredictor,
    )

    ions = json.loads(RADII.read_text(encoding="utf-8"))["ions"]
    radii = {(ion["element"], int(ion["charge"])): float(ion["radius"]) for ion in ions}
    cases = []
    for tolerance in RADII_TOLERANCES:
        rows = []
        for ion in ions:
            name = species(ion["element"], int(ion["charge"]))
            rows.append([name, name, 0.0])
        for index, first in enumerate(ions):
            for second in ions[index + 1 :]:
                if first["charge"] != second["charge"]:
                    continue
                r1 = float(first["radius"])
                r2 = float(second["radius"])
                mismatch = abs(r2 - r1) / max(r1, r2)
                if mismatch > tolerance:
                    continue
                rows.append(
                    [
                        species(first["element"], int(first["charge"])),
                        species(second["element"], int(second["charge"])),
                        -mismatch,
                    ]
                )
        predictor = SubstitutionPredictor(
            lambda_table=rows, alpha=-1000.0, threshold=1e-300
        )
        for label, composition in SUBSTITUTION_CASES.items():
            start = [species(el, charge) for el, charge in composition]
            predictions = predictor.list_prediction(start, to_this_composition=False)
            candidates: dict[tuple[str, str, int, int], float] = {}
            for prediction in predictions:
                substitutions = prediction["substitutions"]
                changed = [
                    (str(original), str(replacement))
                    for original, replacement in substitutions.items()
                    if str(original) != str(replacement)
                ]
                if len(changed) != 1:
                    continue
                from_el, from_charge = parse_species(changed[0][0])
                to_el, to_charge = parse_species(changed[0][1])
                key = (from_el, to_el, from_charge, to_charge)
                mismatch = abs(radii[(to_el, to_charge)] - radii[(from_el, from_charge)]) / max(
                    radii[(to_el, to_charge)], radii[(from_el, from_charge)]
                )
                candidates[key] = mismatch
            ordered = sorted(
                candidates.items(),
                key=lambda item: (item[1], item[0][0], item[0][1], item[0][3]),
            )
            cases.append(
                {
                    "kind": "substitution",
                    "prototype": label,
                    "tolerance": tolerance,
                    "candidates": [
                        {
                            "from": key[0],
                            "to": key[1],
                            "from_charge": key[2],
                            "to_charge": key[3],
                            "mismatch": mismatch,
                        }
                        for key, mismatch in ordered
                    ],
                }
            )
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = prototype_cases() + substitution_cases()
    document = common.envelope(
        generator="scripts/reference/materials/prototypes.py",
        command="python scripts/reference/materials/prototypes.py",
        inputs=[PROTOTYPES, RADII],
        tool_versions=common.versions("pymatgen", "xtalforge"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "prototypes", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
