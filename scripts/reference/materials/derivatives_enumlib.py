"""Derivative structures, disorder and ordering ranking against enumlib and pymatgen.

Task 24.6.4. The "part" counts are produced by enumlib 2.0.6 in all-concentration
mode and checked against the published Hart-Forcade tables; the fixed
occupancy counts come from pymatgen's EnumerateStructureTransformation; the
Ewald ranking comes from pymatgen's OrderDisorderedStructureTransformation.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

_REFERENCE_DIR = str(Path(__file__).resolve().parents[1])
sys.path.insert(0, _REFERENCE_DIR)
import common  # noqa: E402

sys.path.remove(_REFERENCE_DIR)

TOLERANCES = {
    "count_exact": 0.5,
    "occupancy_absolute": 1e-6,
    "composition_absolute": 1e-6,
    "density_relative": 1e-4,
    "ewald_absolute": 1e-8,
}

# Published Hart-Forcade tables (L3):
# Hart & Forcade, Phys. Rev. B 77, 224115 (2008), Table V (binary fcc/bcc)
# and Table VII (ternary fcc/bcc); Hart & Forcade, Phys. Rev. B 80, 014120
# (2009), Table II (hcp binary, by index). The table lists crystallographically
# distinct structures up to species exchange ("part") for each index n.
PUBLISHED_BINARY = {2: 2, 3: 3, 4: 12, 5: 14, 6: 50, 7: 52, 8: 229}
PUBLISHED_TERNARY = {3: 3, 4: 13, 5: 23, 6: 130, 7: 197, 8: 1267}
PUBLISHED_HCP_BINARY = {2: 7, 3: 30, 4: 163}

CASES = [
    {
        "name": "fcc-binary",
        "file": "tests/materials/alloy_fcc_binary.cif",
        "max_index": 8,
        "published": PUBLISHED_BINARY,
        "occupancy_sizes": [2, 4, 6, 8],
    },
    {
        "name": "fcc-ternary",
        "file": "tests/materials/alloy_fcc_ternary.cif",
        "max_index": 8,
        "published": PUBLISHED_TERNARY,
        "occupancy_sizes": [3, 6],
    },
    {
        "name": "bcc-binary",
        "file": "tests/materials/alloy_bcc_binary.cif",
        "max_index": 8,
        "published": PUBLISHED_BINARY,
        "occupancy_sizes": [2, 4, 6, 8],
    },
    {
        "name": "bcc-ternary",
        "file": "tests/materials/alloy_bcc_ternary.cif",
        "max_index": 8,
        "published": PUBLISHED_TERNARY,
        "occupancy_sizes": [3, 6],
    },
    {
        "name": "hcp-binary",
        "file": "tests/materials/alloy_hcp_binary.cif",
        "max_index": 4,
        "published": PUBLISHED_HCP_BINARY,
        "occupancy_sizes": [1, 2, 3, 4],
    },
    {
        "name": "hcp-ternary",
        "file": "tests/materials/alloy_hcp_ternary.cif",
        "max_index": 4,
        "published": {},
        "occupancy_sizes": [3],
    },
]
ORDERING_FILE = "tests/materials/ordering_disordered.cif"
ORDERING_CHARGES = {"Na": 1, "Ca": 2, "Cl": -1}


def enumlib_command() -> str:
    from pymatgen.command_line.enumlib_caller import ENUM_CMD

    if ENUM_CMD is None or shutil.which(ENUM_CMD) is None:
        raise SystemExit("enum.x is not available on PATH; run the reference environment")
    return ENUM_CMD


def enumlib_version(command: str) -> str:
    meta = Path(command).resolve().parent.parent / "conda-meta"
    if meta.is_dir():
        matches = sorted(meta.glob("enumlib-*.json"))
        if matches:
            try:
                return str(json.loads(matches[0].read_text()).get("version", "unknown"))
            except (OSError, ValueError):
                pass
    return "unknown"


def parse_cif(path: Path):
    from pymatgen.io.cif import CifParser

    return CifParser(str(path)).parse_structures(primitive=False)[0]


def write_enum_input(structure, max_index: int, directory: Path) -> None:
    elements = sorted({element.symbol for site in structure for element in site.species.elements})
    labels = {element: index for index, element in enumerate(elements)}
    lines = [structure.formula, "bulk"]
    for row in structure.lattice.matrix:
        lines.append(f"{row[0]:.12f} {row[1]:.12f} {row[2]:.12f}")
    lines.append(str(len(elements)))
    lines.append(str(len(structure)))
    for site in structure:
        cart = structure.lattice.get_cartesian_coords(site.frac_coords)
        allowed = "/".join(
            str(label)
            for label in sorted(labels[element.symbol] for element in site.species.elements)
        )
        lines.append(f"{cart[0]:.12f} {cart[1]:.12f} {cart[2]:.12f} {allowed}")
    lines.append(f"1 {max_index}")
    lines.append("0.0001")
    lines.append("part")
    (directory / "struct_enum.in").write_text("\n".join(lines) + "\n")


def run_enumlib_part(structure, max_index: int, command: str) -> dict[int, int]:
    with tempfile.TemporaryDirectory(prefix="xtalforge-enum-") as temporary:
        directory = Path(temporary)
        write_enum_input(structure, max_index, directory)
        completed = subprocess.run(
            [command],
            cwd=directory,
            check=True,
            capture_output=True,
            text=True,
        )
    counts: dict[int, int] = {}
    for line in completed.stdout.splitlines():
        parts = line.split()
        if len(parts) >= 8 and parts[0].isdigit():
            try:
                volume = int(parts[0])
                count = int(parts[-2])
                float(parts[1])
            except ValueError:
                continue
            counts[volume] = count
    if sorted(counts) != list(range(1, max_index + 1)):
        raise SystemExit(
            f"enum.x did not report all volumes 1..{max_index}: {counts}\n{completed.stdout}"
        )
    return counts


def pymatgen_occupancy_counts(structure, sizes: list[int]) -> dict[str, int]:
    from pymatgen.transformations.advanced_transformations import (
        EnumerateStructureTransformation,
    )

    counts: dict[str, int] = {}
    previous = Path.cwd()
    for size in sizes:
        with tempfile.TemporaryDirectory(prefix="xtalforge-pymatgen-enum-") as temporary:
            os.chdir(temporary)
            try:
                transformation = EnumerateStructureTransformation(
                    min_cell_size=size,
                    max_cell_size=size,
                    sort_criteria="nsites",
                    n_jobs=1,
                )
                structures = transformation.apply_transformation(
                    structure, return_ranked_list=100000
                )
                counts[str(size)] = len(structures)
            finally:
                os.chdir(previous)
    return counts


def disorder_record(structure) -> dict:
    composition = structure.composition
    species = sorted({element.symbol for element in composition.elements})
    sites = []
    for site in structure:
        occupants = sorted(
            (
                {"element": element.symbol, "occupancy": float(amount)}
                for element, amount in site.species.items()
            ),
            key=lambda item: item["element"],
        )
        sites.append(
            {
                "frac": [float(value) for value in site.frac_coords],
                "occupants": occupants,
            }
        )
    return {
        "n_sites": len(structure),
        "composition": [
            {"element": symbol, "amount": float(composition.get(symbol))}
            for symbol in species
        ],
        "density": float(structure.density),
        "sites": sites,
    }


def ordering_record(path: Path) -> dict:
    from pymatgen.transformations.standard_transformations import (
        OrderDisorderedStructureTransformation,
    )

    structure = parse_cif(path)
    structure.add_oxidation_state_by_element(ORDERING_CHARGES)
    transformation = OrderDisorderedStructureTransformation()
    ranked = transformation.apply_transformation(structure, return_ranked_list=100)
    energies = [float(entry["energy"]) for entry in ranked]
    if energies != sorted(energies):
        raise SystemExit("pymatgen ordering energies are not sorted")
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "charges": ORDERING_CHARGES,
        "n_orderings": len(energies),
        "energies_ev": energies,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    command = enumlib_command()
    cases = []
    for case in CASES:
        path = common.ROOT / case["file"]
        structure = parse_cif(path)
        enum_counts = run_enumlib_part(structure, case["max_index"], command)
        for index, expected in case["published"].items():
            if enum_counts.get(index) != expected:
                raise SystemExit(
                    f"{case['name']} index {index}: enumlib {enum_counts.get(index)} != published {expected}"
                )
        cases.append(
            {
                "name": case["name"],
                "file": case["file"],
                "max_index": case["max_index"],
                "part_counts": {str(index): enum_counts[index] for index in sorted(enum_counts)},
                "published_part_counts": {
                    str(index): expected
                    for index, expected in sorted(case["published"].items())
                },
                "occupancy_counts": pymatgen_occupancy_counts(
                    structure, case["occupancy_sizes"]
                ),
                "disorder": disorder_record(structure),
            }
        )
    ordering = ordering_record(common.ROOT / ORDERING_FILE)
    if ordering["n_orderings"] != math.comb(4, 2):
        raise SystemExit(f"unexpected pymatgen ordering count: {ordering['n_orderings']}")
    tool_versions = common.versions("pymatgen", "spglib")
    tool_versions["enumlib"] = enumlib_version(command)
    inputs = [common.ROOT / case["file"] for case in CASES] + [common.ROOT / ORDERING_FILE]
    document = common.envelope(
        generator="scripts/reference/materials/derivatives_enumlib.py",
        command="python scripts/reference/materials/derivatives_enumlib.py",
        inputs=inputs,
        tool_versions=tool_versions,
        tolerances=TOLERANCES,
        cases=cases + [{"name": "ewald-orderings", **ordering}],
    )
    return common.finish("materials", "derivatives_enumlib", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
