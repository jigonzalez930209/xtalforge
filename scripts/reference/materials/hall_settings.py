"""Generates one structure per Hall setting (Task 24.1.3).

spglib's operation database supplies the general positions; two different
species on two general orbits break accidental extra symmetry. The expected
dataset is recorded so a Rust test can check every setting rather than the
corpus subset.

    python scripts/reference/materials/hall_settings.py
    python scripts/reference/materials/hall_settings.py --check
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402
import hall_affine  # noqa: E402

OUTPUT = common.ROOT / "tests" / "materials" / "hall"
SYMPREC = 1e-5


def lattice_for(number: int, hall: int):
    from pymatgen.core import Lattice

    kind = __import__("spglib").get_spacegroup_type(hall)
    choice = str(kind.choice).lower() if kind is not None else ""
    if number <= 2:
        return Lattice.from_parameters(5.1, 6.2, 7.3, 80.0, 85.0, 95.0)
    if number <= 15:
        if "c" in choice:
            return Lattice.from_parameters(5.1, 6.2, 7.3, 90.0, 90.0, 105.0)
        if "a" in choice:
            return Lattice.from_parameters(5.1, 6.2, 7.3, 105.0, 90.0, 90.0)
        return Lattice.from_parameters(5.1, 6.2, 7.3, 90.0, 105.0, 90.0)
    if number <= 74:
        return Lattice.from_parameters(5.1, 6.2, 7.3, 90.0, 90.0, 90.0)
    if number <= 142:
        return Lattice.from_parameters(5.1, 5.1, 7.3, 90.0, 90.0, 90.0)
    if number <= 194:
        if choice == "r":
            return Lattice.rhombohedral(7.3, 75.0)
        return Lattice.from_parameters(5.1, 5.1, 7.3, 90.0, 90.0, 120.0)
    return Lattice.from_parameters(5.1, 5.1, 5.1, 90.0, 90.0, 90.0)


def invariant(structure, operations, tolerance=1e-4):
    import numpy as np

    fracs = np.asarray(structure.frac_coords)
    species = [site.specie.symbol for site in structure]
    matrix = np.asarray(structure.lattice.matrix)
    for rotation, translation in zip(operations["rotations"], operations["translations"]):
        mapped = (rotation @ fracs.T).T + translation
        for index, point in enumerate(mapped):
            distances = []
            for candidate in fracs:
                delta = point - candidate
                delta -= np.round(delta)
                cart = delta @ matrix
                distances.append(np.linalg.norm(cart))
            order = np.argsort(distances)
            if not any(
                species[other] == species[index] and distances[other] <= tolerance
                for other in order[:4]
            ):
                return False
    return True


def unique_positions(positions):
    import numpy as np

    unique = []
    for position in positions:
        wrapped = np.mod(position, 1.0)
        if not any(np.allclose(wrapped, other, atol=1e-6) for other in unique):
            unique.append(wrapped)
    return unique



def standardize_expected(structure):
    import numpy as np
    import spglib

    cell = (
        np.asarray(structure.lattice.matrix),
        np.asarray(structure.frac_coords),
        np.asarray(structure.atomic_numbers),
    )
    lattice, _positions, numbers = spglib.standardize_cell(
        cell, to_primitive=False, no_idealize=False, symprec=SYMPREC
    )
    dataset = spglib.get_symmetry_dataset(
        (lattice, _positions, numbers), symprec=SYMPREC
    )
    return {
        "std_lattice": [[float(value) for value in row] for row in lattice],
        "std_volume": float(abs(np.linalg.det(lattice))),
        "std_n_atoms": len(numbers),
        "std_number": int(dataset.number) if dataset is not None else 0,
    }

def build(hall: int) -> dict | None:
    import spglib
    from pymatgen.core import Structure
    from pymatgen.io.cif import CifWriter

    kind = spglib.get_spacegroup_type(hall)
    if kind is None:
        return None
    operations = spglib.get_symmetry_from_database(hall)
    if operations is None:
        return None
    lattice = lattice_for(int(kind.number), hall)
    for attempt in range(8):
        shift = 0.013 * (attempt + 1)
        seeds = [
            ("Si", [0.123 + shift, 0.234, 0.345]),
            ("O", [0.057, 0.418 + shift, 0.271]),
        ]
        positions = []
        species = []
        for element, seed in seeds:
            generated = []
            for rotation, translation in zip(operations["rotations"], operations["translations"]):
                generated.append(rotation @ seed + translation)
            for position in unique_positions(generated):
                positions.append(position)
                species.append(element)
        structure = Structure(lattice, species, positions, coords_are_cartesian=False)
        dataset = spglib.get_symmetry_dataset(
            (structure.lattice.matrix, structure.frac_coords, structure.atomic_numbers),
            symprec=SYMPREC,
        )
        if (
            dataset is not None
            and int(dataset.number) == int(kind.number)
            and invariant(structure, operations)
        ):
            result = {
                "hall_number": int(dataset.hall_number),
                "requested_hall": hall,
                "number": int(kind.number),
                "international": str(kind.international_short),
                "hall_symbol": str(kind.hall_symbol),
                "choice": str(kind.choice),
                "pointgroup": str(kind.pointgroup_international),
                "n_operations": len(dataset.rotations),
                "n_atoms": len(structure),
                "file": f"tests/materials/hall/hall_{hall:03}.cif",
                "structure": structure,
                "writer": CifWriter(structure, symprec=None),
            }
            result.update(standardize_expected(structure))
            return result
    return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = []
    failures = []
    bases = {}
    for hall in range(1, 531):
        built = build(hall)
        if built is None:
            failures.append(hall)
            continue
        structure = built.pop("structure")
        writer = built.pop("writer")
        OUTPUT.mkdir(parents=True, exist_ok=True)
        (common.ROOT / built["file"]).write_text(str(writer))
        cases.append(built)
        bases.setdefault(built["number"], (built["hall_number"], structure))
    covered = {case["hall_number"] for case in cases}
    for hall in range(1, 531):
        if hall in covered:
            continue
        import spglib

        kind = spglib.get_spacegroup_type(hall)
        if kind is None or int(kind.number) not in bases:
            continue
        base_hall, base_structure = bases[int(kind.number)]
        transformed = hall_affine.find_transform(base_structure, base_hall, hall)
        if transformed is None:
            continue
        operations = spglib.get_symmetry_from_database(hall)
        dataset = spglib.get_symmetry_dataset(
            (transformed.lattice.matrix, transformed.frac_coords, transformed.atomic_numbers),
            symprec=1e-5,
        )
        case = {
            "hall_number": int(dataset.hall_number),
            "requested_hall": hall,
            "number": int(kind.number),
            "international": str(kind.international_short),
            "hall_symbol": str(kind.hall_symbol),
            "choice": str(kind.choice),
            "pointgroup": str(kind.pointgroup_international),
            "n_operations": len(dataset.rotations),
            "n_atoms": len(transformed),
            "file": f"tests/materials/hall/hall_{hall:03}.cif",
            "source_hall": base_hall,
        }
        case.update(standardize_expected(transformed))
        from pymatgen.io.cif import CifWriter

        (common.ROOT / case["file"]).write_text(str(CifWriter(transformed, symprec=None)))
        cases.append(case)
    missing = sorted({hall for hall in range(1, 531)} - {case["hall_number"] for case in cases})
    if missing:
        print(f"no structure for {len(missing)} Hall numbers: {missing[:40]}...", file=sys.stderr)
    document = common.envelope(
        generator="scripts/reference/materials/hall_settings.py",
        command="python scripts/reference/materials/hall_settings.py",
        inputs=[],
        tool_versions=common.versions("spglib", "pymatgen", "numpy"),
        tolerances={"symprec_A": SYMPREC, "number_exact": 0.5},
        cases=cases,
    )
    return common.finish("materials", "hall_settings", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
