"""Settings and perturbation variants of the catalogue (Task 24.1.2).

For every material the generator writes, with gemmi/spglib (never
xtalforge): the primitive and conventional cells, an axis permutation, an
origin shift, a randomly rotated Cartesian frame, a 2x1x3 supercell and two
rattled copies (1e-4 and 1e-2 Angstrom, fixed seed). Each case records the
invariants that must survive: formula, atom count, volume ratio and the
space-group number Hall number that spglib detects on the same variant.

    python scripts/reference/materials/variants.py
    python scripts/reference/materials/variants.py --check
"""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MATERIALS = common.ROOT / "tests" / "materials"
VARIANTS = MATERIALS / "variants"
SYMPREC = 1e-5
RATTLE_SEED = 20261210
ROTATION = (0.31, 0.47, 0.19)


def ordered(structure):
    if structure.is_ordered:
        return structure
    structure = structure.copy()
    for site in structure:
        amounts = list(site.species.items())
        site.species = max(amounts, key=lambda item: item[1])[0]
    return structure


def dataset_of(structure):
    import spglib

    result = spglib.get_symmetry_dataset(
        (structure.lattice.matrix, structure.frac_coords, structure.atomic_numbers),
        symprec=SYMPREC,
    )
    if result is None:
        return None
    return {
        "number": int(result.number),
        "hall_number": int(result.hall_number),
        "international": str(result.international),
        "n_operations": len(result.rotations),
    }


def rotation_matrix():
    import numpy as np

    x, y, z = ROTATION
    rx = np.array([[1, 0, 0], [0, math.cos(x), -math.sin(x)], [0, math.sin(x), math.cos(x)]])
    ry = np.array([[math.cos(y), 0, math.sin(y)], [0, 1, 0], [-math.sin(y), 0, math.cos(y)]])
    rz = np.array([[math.cos(z), -math.sin(z), 0], [math.sin(z), math.cos(z), 0], [0, 0, 1]])
    return rz @ ry @ rx


def case(structure, slug, kind, invariants, parent_volume):
    from pymatgen.io.cif import CifWriter

    directory = VARIANTS / slug
    directory.mkdir(parents=True, exist_ok=True)
    path = directory / f"{kind}.cif"
    path.write_text(str(CifWriter(structure, symprec=None)))
    volume = float(structure.volume)
    detected = dataset_of(structure)
    return {
        "slug": slug,
        "kind": kind,
        "file": path.relative_to(common.ROOT).as_posix(),
        "n_atoms": len(structure),
        "formula": structure.composition.reduced_formula,
        "volume": volume,
        "volume_ratio": volume / parent_volume if parent_volume else 1.0,
        "expected": detected,
        "invariants": invariants,
    }


def build_material(record: dict) -> list[dict]:
    import numpy as np
    import spglib
    from pymatgen.core import Lattice, Structure

    source = Structure.from_file(str(common.ROOT / record["file"]))
    source = ordered(source)
    parent_volume = float(source.volume)
    cases = [
        case(
            source,
            record["slug"],
            "source",
            ["formula", "volume", "space_group"],
            parent_volume,
        )
    ]
    for to_primitive, kind in ((True, "primitive"), (False, "conventional")):
        lattice, positions, numbers = spglib.standardize_cell(
            (source.lattice.matrix, source.frac_coords, source.atomic_numbers),
            to_primitive=to_primitive,
            no_idealize=False,
            symprec=SYMPREC,
        )
        structure = Structure(Lattice(lattice), numbers, positions, coords_are_cartesian=False)
        cases.append(
            case(
                structure,
                record["slug"],
                kind,
                ["formula", "space_group", "volume_ratio"],
                parent_volume,
            )
        )
    detected = dataset_of(source)
    orthorhombic_or_lower = detected is not None and 2 < detected["number"] <= 74
    permutations = [(1, 2, 0), (2, 0, 1)] if orthorhombic_or_lower else []
    for index, order in enumerate(permutations):
        matrix = source.lattice.matrix[np.array(order)]
        frac = source.frac_coords[:, np.array(order)]
        permuted = Structure(
            Lattice(matrix), source.species, frac, coords_are_cartesian=False
        )
        cases.append(
            case(
                permuted,
                record["slug"],
                f"axis_permutation_{index + 1}",
                ["formula", "volume", "space_group"],
                parent_volume,
            )
        )
    shift = np.array([0.137, 0.241, 0.319])
    shifted = Structure(
        source.lattice,
        source.species,
        np.mod(source.frac_coords + shift, 1.0),
        coords_are_cartesian=False,
    )
    cases.append(
        case(shifted, record["slug"], "origin_shift", ["formula", "volume", "space_group"], parent_volume)
    )
    rotated = Structure(
        Lattice(source.lattice.matrix @ rotation_matrix().T),
        source.species,
        source.frac_coords,
        coords_are_cartesian=False,
    )
    cases.append(
        case(rotated, record["slug"], "rotated_frame", ["formula", "volume", "space_group"], parent_volume)
    )
    supercell = source.copy()
    supercell.make_supercell([2, 1, 3])
    cases.append(
        case(
            supercell,
            record["slug"],
            "supercell_2_1_3",
            ["formula", "volume_ratio", "space_group"],
            parent_volume,
        )
    )
    for distance, kind in ((1e-4, "rattled_1e-4"), (1e-2, "rattled_1e-2")):
        rattled = source.copy()
        rattled.perturb(distance, seed=RATTLE_SEED)
        cases.append(
            case(
                rattled,
                record["slug"],
                kind,
                ["formula", "volume", "space_group_at_or_below_parent"],
                parent_volume,
            )
        )
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    materials = json.loads((MATERIALS / "materials.json").read_text())["materials"]
    cases = []
    inputs = [MATERIALS / "materials.json"]
    for record in materials:
        inputs.append(common.ROOT / record["file"])
        try:
            cases.extend(build_material(record))
        except Exception as error:  # noqa: BLE001 - report and continue
            print(f"ERROR {record['slug']}: {error}", file=sys.stderr)
    document = common.envelope(
        generator="scripts/reference/materials/variants.py",
        command="python scripts/reference/materials/variants.py",
        inputs=inputs,
        tool_versions=common.versions("gemmi", "spglib", "pymatgen", "numpy"),
        tolerances={"symprec_A": SYMPREC, "volume_relative": 1e-7, "atom_count_exact": 0.5},
        cases=cases,
    )
    return common.finish("materials", "variants", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
