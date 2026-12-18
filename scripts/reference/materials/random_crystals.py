"""Random crystal generators against spglib and PyXtal (Task 24.11.5)."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {
    "symprec_angstrom": 1e-3,
    "min_distance_angstrom": 1e-4,
    "geometry_angstrom": 1e-3,
    "angle_degrees": 0.1,
}
SPACE_SPECIAL = {
    225: {"C": 4, "N": 8, "O": 24},
    226: {"C": 8, "N": 24, "O": 96},
    227: {"C": 8, "N": 16, "O": 32},
    228: {"C": 16, "N": 32, "O": 96},
}
MOLECULE_GROUPS = [1, 2, 9, 14, 15, 35, 62, 88, 129, 166, 194]
WATER_XYZ = "3\nwater\nO 0 0 0\nH 0.96 0 0\nH -0.24 0.93 0\n"
STAT_SEEDS = [1, 2, 3]
OURS_STATS_ATTEMPTS = 64
PYXTAL_MAX_COUNT = 10


def round6(value):
    return round(float(value), 6)


def generate(kind, number, composition, seed, max_attempts):
    import xtalforge

    if kind == "space-group":
        result = xtalforge.generate_crystal(
            composition, space_group=number, seed=seed, attempts=max_attempts
        )
    elif kind == "layer-group":
        result = xtalforge.generate_layer_crystal(
            composition, layer_group=number, seed=seed, attempts=max_attempts
        )
    elif kind == "rod-group":
        result = xtalforge.generate_rod_crystal(
            composition,
            rod_group=number,
            seed=seed,
            repeat=8.0,
            min_distance=1.0,
            attempts=max_attempts,
        )
    else:
        raise ValueError(kind)
    return result


def p1_structure(structure):
    import xtalforge

    obj = xtalforge.Structure._from_json(json.dumps(structure))
    p1 = obj.p1()
    document = json.loads(obj._p1_json())["structure"]
    return p1, document


def p1_cell(document):
    import numpy as np
    from ase.data import atomic_numbers

    lattice = np.asarray(document["lattice"], dtype=float)
    positions = [site["frac"] for site in document["sites"]]
    numbers = [atomic_numbers[site["element"]] for site in document["sites"]]
    return lattice, positions, numbers


def spglib_detected(document, dim):
    import spglib

    cell = p1_cell(document)
    if dim == 2:
        dataset = spglib.get_symmetry_layerdataset(cell, symprec=1e-3)
    else:
        dataset = spglib.get_symmetry_dataset(cell, symprec=1e-3)
    assert dataset is not None
    return int(dataset.number)


def minimum_distance_ok(document, minimum):
    from ase import Atoms
    from ase.neighborlist import neighbor_list

    lattice, positions, numbers = p1_cell(document)
    atoms = Atoms(numbers=numbers, scaled_positions=positions, cell=lattice, pbc=True)
    _, _, distances = neighbor_list("ijd", atoms, cutoff=float(minimum))
    for distance in distances:
        if 1e-6 < distance < minimum - 1e-4:
            return False
    return True


def pyxtal_group(number, dim):
    from pyxtal.symmetry import Group

    return Group(number, dim=dim)


def wyckoff_multiplicities(group):
    return {position.letter: int(position.multiplicity) for position in group.Wyckoff_positions}


def per_site_counts(p1, n_sites):
    counts = [0] * n_sites
    for atom in p1.atoms:
        counts[int(atom["site_idx"])] += 1
    return counts


def pyxtal_preserves(group, document):
    import numpy as np

    lattice, positions, _ = p1_cell(document)
    del lattice
    atoms = [
        (site["element"], np.asarray(site["frac"], dtype=float))
        for site in document["sites"]
    ]
    general = max(group.Wyckoff_positions, key=lambda position: position.multiplicity)
    for operation in general.ops:
        rotation = np.asarray(operation.rotation_matrix, dtype=float)
        translation = np.asarray(operation.translation_vector, dtype=float)
        for element, frac in atoms:
            image = rotation @ frac + translation
            matched = False
            for other_element, other_frac in atoms:
                if other_element != element:
                    continue
                delta = image - other_frac
                delta -= np.rint(delta)
                if abs(delta).max() < 1e-5:
                    matched = True
                    break
            if not matched:
                return False
    return True


def ours_statistics(kind, number, composition):
    successes = 0
    attempts = []
    for seed in STAT_SEEDS:
        try:
            result = generate(kind, number, composition, seed, OURS_STATS_ATTEMPTS)
        except Exception:
            continue
        successes += 1
        attempts.append(int(result["attempt"]))
    return {
        "seeds": STAT_SEEDS,
        "max_attempts": OURS_STATS_ATTEMPTS,
        "successes": successes,
        "mean_attempt": round6(sum(attempts) / len(attempts)) if attempts else 0.0,
    }


def pyxtal_statistics(kind, number, composition, dim):
    from pyxtal import pyxtal

    species = list(composition)
    counts = [int(composition[element]) for element in species]
    successes = 0
    attempts = []
    for seed in STAT_SEEDS:
        builder = pyxtal(random_state=seed)
        kwargs = {
            "dim": dim,
            "group": number,
            "species": species,
            "numIons": counts,
            "max_count": PYXTAL_MAX_COUNT,
            "random_state": seed,
        }
        if kind == "layer-group":
            kwargs["area"] = 10.0 * sum(counts)
            kwargs["thickness"] = 6.0
        try:
            structure = builder.from_random(**kwargs)
        except Exception:
            continue
        successes += 1
        attempts.append(max(1, int(getattr(structure, "numattempts", 0))))
    return {
        "max_count": PYXTAL_MAX_COUNT,
        "successes": successes,
        "mean_attempts": round6(sum(attempts) / len(attempts)) if attempts else 0.0,
    }


def group_case(kind, number, group, mult, composition, max_attempts):
    seed = None
    result = None
    best_attempt = None
    for candidate in range(1, 13):
        try:
            candidate_result = generate(
                kind, number, composition, candidate, max_attempts
            )
        except Exception:
            continue
        if best_attempt is None or int(candidate_result["attempt"]) < best_attempt:
            best_attempt = int(candidate_result["attempt"])
            seed = candidate
            result = candidate_result
        if best_attempt == 1:
            break
    assert result is not None, (kind, number, composition)
    p1, document = p1_structure(result["structure"])
    letters = [str(letter) for letter in result["wyckoffs"]]
    counts = per_site_counts(p1, len(result["structure"]["sites"]))
    assert len(letters) == len(counts), (kind, number, letters, counts)
    expected = [mult[letter] for letter in letters]
    assert counts == expected, (kind, number, counts, expected, letters)
    total = sum(int(value) for value in composition.values())
    assert sum(counts) == total, (kind, number, sum(counts), total, letters)
    assert minimum_distance_ok(document, 1.0), (kind, number, composition)
    record = {
        "composition": dict(composition),
        "seed": seed,
        "max_attempts": max_attempts,
        "attempt": int(result["attempt"]),
        "wyckoffs": letters,
        "orbit_multiplicities": counts,
        "minimum_distance_ok": True,
        "statistics": {
            "xtalforge": ours_statistics(kind, number, composition),
            "pyxtal": pyxtal_statistics(kind, number, composition, 3 if kind == "space-group" else 2 if kind == "layer-group" else 1),
        },
    }
    if kind == "space-group":
        detected = spglib_detected(document, 3)
        assert detected == number, (number, detected)
        record["spglib_group"] = detected
    elif kind == "layer-group":
        detected = spglib_detected(document, 2)
        assert detected == number, (number, detected)
        record["spglib_group"] = detected
    else:
        assert pyxtal_preserves(group, document), number
        record["pyxtal_operations_preserve"] = True
        record["operation_count"] = len(
            max(group.Wyckoff_positions, key=lambda position: position.multiplicity).ops
        )
    return record


def group_entry(kind, number, dim, compositions, max_attempts):
    group = pyxtal_group(number, dim)
    mult = wyckoff_multiplicities(group)
    return {
        "kind": kind,
        "number": number,
        "symbol": group.symbol.replace(" ", ""),
        "general_multiplicity": max(mult.values()),
        "wyckoff_multiplicities": mult,
        "cases": [
            group_case(kind, number, group, mult, composition, max_attempts)
            for composition in compositions
        ],
    }


def minimum_frac_distance(first, second, lattice):
    import numpy as np

    delta = np.asarray(second, float) - np.asarray(first, float)
    best = math.inf
    for shift in (
        (i, j, k)
        for i in (-1, 0, 1)
        for j in (-1, 0, 1)
        for k in (-1, 0, 1)
    ):
        cart = (delta + np.asarray(shift, float)) @ lattice
        best = min(best, float(np.linalg.norm(cart)))
    return best


def molecule_entry(number):
    import math

    import numpy as np
    import xtalforge

    group = pyxtal_group(number, 3)
    mult = wyckoff_multiplicities(group)
    general = max(group.Wyckoff_positions, key=lambda position: position.multiplicity)
    general_letter = str(general.letter)
    seed = None
    result = None
    p1 = None
    document = None
    best_attempt = None
    for candidate in range(1, 21):
        try:
            attempt = xtalforge.generate_molecule_crystal(
                WATER_XYZ,
                space_group=number,
                copies=1,
                seed=candidate,
                volume_per_atom=60.0,
                min_distance=1.0,
                attempts=300,
            )
        except Exception:
            continue
        structure = xtalforge.Structure._from_json(json.dumps(attempt["structure"]))
        candidate_p1 = structure.p1()
        candidate_document = json.loads(structure._p1_json())["structure"]
        letters = [str(letter) for letter in attempt["wyckoffs"]]
        oxygen = [atom for atom in candidate_p1.atoms if atom["element"] == "O"]
        if (
            letters != [general_letter]
            or len(oxygen) != int(attempt["molecules_per_cell"])
        ):
            continue
        if best_attempt is None or int(attempt["attempt"]) < best_attempt:
            best_attempt = int(attempt["attempt"])
            seed = candidate
            result = attempt
            p1 = candidate_p1
            document = candidate_document
        if best_attempt == 1:
            break
    assert result is not None, ("molecule", number)
    letters = [str(letter) for letter in result["wyckoffs"]]
    assert mult[letters[0]] == int(result["molecules_per_cell"]), (number, letters, mult)
    lattice, _, _ = p1_cell(document)
    oxygen_atoms = [atom for atom in p1.atoms if atom["element"] == "O"]
    groups = [[atom] for atom in oxygen_atoms]
    for atom in p1.atoms:
        if atom["element"] != "H":
            continue
        nearest = min(
            range(len(oxygen_atoms)),
            key=lambda index: minimum_frac_distance(
                atom["frac"], oxygen_atoms[index]["frac"], lattice
            ),
        )
        groups[nearest].append(atom)
    for atoms in groups:
        assert len(atoms) == 3, (number, len(atoms))
        for atom in atoms[1:]:
            assert minimum_frac_distance(atom["frac"], atoms[0]["frac"], lattice) < 1.2
    minimum = math.inf
    for first in range(len(groups)):
        for second in range(first + 1, len(groups)):
            for left in groups[first]:
                for right in groups[second]:
                    minimum = min(
                        minimum,
                        minimum_frac_distance(left["frac"], right["frac"], lattice),
                    )
    if len(groups) > 1:
        assert minimum >= 1.0 - 1e-4, (number, minimum)
        recorded_minimum = round6(minimum)
    else:
        recorded_minimum = None
    detected = spglib_detected(document, 3)
    assert detected == number, (number, detected)
    return {
        "kind": "molecule-crystal",
        "number": number,
        "symbol": group.symbol.replace(" ", ""),
        "molecule": "water",
        "wyckoff_multiplicities": mult,
        "cases": [
            {
                "copies": 1,
                "seed": seed,
                "volume_per_atom": 60.0,
                "min_distance": 1.0,
                "max_attempts": 300,
                "attempt": int(result["attempt"]),
                "wyckoffs": letters,
                "molecules_per_cell": int(result["molecules_per_cell"]),
                "spglib_group": detected,
                "minimum_intermolecular_distance": recorded_minimum,
            }
        ],
    }

def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = []
    for number in range(1, 231):
        group = pyxtal_group(number, 3)
        mult = wyckoff_multiplicities(group)
        m = max(mult.values())
        ternary = SPACE_SPECIAL.get(number, {"C": m, "N": m, "O": m})
        binary = {"C": m, "N": m}
        cases.append(
            group_entry(
                "space-group",
                number,
                3,
                [binary, ternary],
                500,
            )
        )
    for number in range(1, 81):
        group = pyxtal_group(number, 2)
        m = max(position.multiplicity for position in group.Wyckoff_positions)
        cases.append(
            group_entry(
                "layer-group",
                number,
                2,
                [{"C": m, "N": m}, {"C": m, "N": m, "O": m}],
                500,
            )
        )
    for number in range(1, 76):
        group = pyxtal_group(number, 1)
        m = max(position.multiplicity for position in group.Wyckoff_positions)
        cases.append(
            group_entry(
                "rod-group",
                number,
                1,
                [{"C": m, "N": m}, {"C": m, "N": m, "O": m}],
                128,
            )
        )
    for number in MOLECULE_GROUPS:
        cases.append(molecule_entry(number))
    document = common.envelope(
        generator="scripts/reference/materials/random_crystals.py",
        command="python scripts/reference/materials/random_crystals.py",
        inputs=["crates/xtalforge-generation/data/rod_groups.json"],
        tool_versions=common.versions(
            "ase", "numpy", "pymatgen", "pyxtal", "spglib", "xtalforge"
        ),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "random_crystals", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
