"""Magnetic ordering enumeration against pymatgen MagneticStructureEnumerator.

Task 24.10.6. The enumerator is run with automatic strategies disabled and
``max_cell_size = 1`` on primitive two-magnetic-site cells, where the
ferromagnetic and antiferromagnetic strategies cover the same orderings as the
xtalforge fixed-supercell enumeration. Reference configurations are mapped
back onto the input site order and normalised so that the first magnetic
moment is positive.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import tempfile
import sys
import warnings
from pathlib import Path

warnings.filterwarnings("ignore")

_REFERENCE_DIR = str(Path(__file__).resolve().parents[1])
sys.path.insert(0, _REFERENCE_DIR)
import common  # noqa: E402

sys.path.remove(_REFERENCE_DIR)

INPUT = "tests/materials/magnetic_orderings.json"
TOLERANCES = {"count_exact": 0.5, "moment_absolute": 1e-9}


def enumlib_version() -> str:
    from pymatgen.command_line.enumlib_caller import ENUM_CMD

    if ENUM_CMD is None:
        return "unknown"
    command = shutil.which(ENUM_CMD) or ENUM_CMD
    meta = Path(command).resolve().parent.parent / "conda-meta"
    if meta.is_dir():
        matches = sorted(meta.glob("enumlib-*.json"))
        if matches:
            try:
                return str(json.loads(matches[0].read_text()).get("version", "unknown"))
            except (OSError, ValueError):
                pass
    return "unknown"


def map_configuration(structure, returned) -> list[float]:
    import numpy as np

    moments = [0.0] * len(structure)
    for site in returned:
        frac = structure.lattice.get_fractional_coords(site.coords)
        best = None
        best_distance = 1e9
        for index, original in enumerate(structure):
            if original.specie.symbol != site.specie.symbol:
                continue
            delta = frac - original.frac_coords
            delta -= np.round(delta)
            distance = float(np.linalg.norm(structure.lattice.get_cartesian_coords(delta)))
            if distance < best_distance:
                best_distance = distance
                best = index
        if best is None or best_distance > 1e-4:
            raise SystemExit(
                f"could not map {site.specie} at {site.frac_coords} onto the input cell"
            )
        spin = getattr(site.specie, "spin", None)
        moments[best] = 0.0 if spin is None else float(spin)
    for value in moments:
        if abs(value) > 1e-12:
            if value < 0.0:
                moments = [-entry for entry in moments]
            break
    return moments


def case_record(case: dict) -> dict:
    from pymatgen.analysis.magnetism.analyzer import MagneticStructureEnumerator
    from pymatgen.core import Lattice, Structure

    structure = Structure(
        Lattice(case["lattice"]),
        [site["element"] for site in case["sites"]],
        [site["frac"] for site in case["sites"]],
    )
    structure.add_site_property(
        "magmom", [float(site["magmom"]) for site in case["sites"]]
    )
    previous = Path.cwd()
    with tempfile.TemporaryDirectory(prefix="xtalforge-magnetic-enum-") as temporary:
        os.chdir(temporary)
        try:
            enumerator = MagneticStructureEnumerator(
                structure,
                default_magmoms={
                    key: float(value) for key, value in case["default_magmoms"].items()
                },
                automatic=False,
                truncate_by_symmetry=False,
                transformation_kwargs={"max_cell_size": 1},
                max_orderings=64,
            )
        finally:
            os.chdir(previous)
    if len(enumerator.ordered_structures) > 8:
        raise SystemExit(f"{case['name']}: unexpected enumerator count")
    for returned in enumerator.ordered_structures:
        if len(returned) != len(structure):
            raise SystemExit(
                f"{case['name']}: enumerator changed the cell size to {len(returned)}"
            )
    configurations = [
        map_configuration(structure, returned)
        for returned in enumerator.ordered_structures
    ]
    configurations.sort()
    return {
        "name": case["name"],
        "n_orderings": len(configurations),
        "configurations": configurations,
        "origins": sorted(enumerator.ordered_structure_origins),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    source = json.loads((common.ROOT / INPUT).read_text())
    cases = [case_record(case) for case in source["cases"]]
    if any(case["n_orderings"] != 2 for case in cases):
        raise SystemExit("expected two magnetic orderings per primitive two-site cell")
    tool_versions = common.versions("pymatgen", "spglib")
    tool_versions["enumlib"] = enumlib_version()
    document = common.envelope(
        generator="scripts/reference/materials/magnetic_orderings.py",
        command="python scripts/reference/materials/magnetic_orderings.py",
        inputs=[common.ROOT / INPUT],
        tool_versions=tool_versions,
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "magnetic_orderings", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
