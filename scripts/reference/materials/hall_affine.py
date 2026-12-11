"""Affine maps between Hall settings of the same space group (Task 24.1.3).

A change of setting is `x' = P x + s` with `P` a signed permutation (or a
unimodular integer matrix for a few cell choices) and `s` an origin shift.
The module finds the map by matching operation sets and applies it to a
structure generated in one setting. Rhombohedral/hexagonal transformations
are not unimodular and are left to the spglib primitive/conventional cells.
"""

from __future__ import annotations

import itertools

import numpy as np


def signed_permutations() -> list[np.ndarray]:
    matrices = []
    for permutation in itertools.permutations(range(3)):
        for signs in itertools.product((1, -1), repeat=3):
            matrix = np.zeros((3, 3), dtype=int)
            for row, column in enumerate(permutation):
                matrix[row, column] = signs[row]
            matrices.append(matrix)
    return matrices


def _mod_close(first, second, tolerance=1e-6) -> bool:
    difference = np.asarray(first) - np.asarray(second)
    difference -= np.round(difference)
    return bool(np.all(np.abs(difference) <= tolerance))


def _operation_map(rotations, translations, p):
    mapping = {}
    for index, rotation in enumerate(rotations):
        transformed = p @ rotation @ np.linalg.inv(p)
        transformed = np.rint(transformed).astype(int)
        key = tuple(transformed.flatten())
        mapping[index] = key
    return mapping


def find_shift(base, target, p):
    rotations, translations = base
    target_rotations, target_translations = target
    keys = {}
    for index, rotation in enumerate(target_rotations):
        keys.setdefault(tuple(rotation.flatten()), []).append(index)
    mapped = _operation_map(rotations, translations, p)
    if any(key not in keys for key in mapped.values()):
        return None
    rows = []
    rhs = []
    for index, key in enumerate(mapped.values()):
        rotation = rotations[index]
        transformed = np.rint(p @ rotation @ np.linalg.inv(p)).astype(int)
        matrix = np.eye(3, dtype=int) - transformed
        target_index = keys[key][0]
        rows.append(matrix)
        rhs.append(p @ translations[index] - target_translations[target_index])
    a = np.vstack(rows).astype(float)
    b = np.concatenate(rhs)
    solution, _, _, singular = np.linalg.lstsq(a, b, rcond=1e-9)
    rank = int(np.sum(singular > 1e-9))
    _, _, vt = np.linalg.svd(a)
    nullspace = vt[rank:].T
    grids = [np.arange(12) / 12.0 for _ in range(nullspace.shape[1])]
    if not grids:
        candidates = [solution]
    else:
        candidates = [
            solution + nullspace @ np.asarray(coefficients)
            for coefficients in itertools.product(*grids)
        ]
    for candidate in candidates:
        shift = np.mod(candidate, 1.0)
        if verify(base, target, p, shift):
            return shift
    return None


def verify(base, target, p, shift) -> bool:
    rotations, translations = base
    target_rotations, target_translations = target
    for rotation, translation in zip(rotations, translations):
        transformed = np.rint(p @ rotation @ np.linalg.inv(p)).astype(int)
        moved = p @ translation + shift - transformed @ shift
        if not any(
            np.array_equal(transformed, candidate)
            and _mod_close(moved, other_translation)
            for candidate, other_translation in zip(target_rotations, target_translations)
        ):
            return False
    return True


def operations(hall: int):
    import spglib

    result = spglib.get_symmetry_from_database(hall)
    if result is None:
        return None
    return (
        np.asarray(result["rotations"], dtype=int),
        np.asarray(result["translations"], dtype=float),
    )


def transform(structure, p, shift):
    from pymatgen.core import Lattice, Structure

    matrix = np.asarray(structure.lattice.matrix, dtype=float)
    new_matrix = (matrix.T @ np.linalg.inv(p)).T
    frac = np.asarray(structure.frac_coords, dtype=float)
    new_frac = (p @ frac.T).T + shift
    return Structure(
        Lattice(new_matrix), structure.species, new_frac, coords_are_cartesian=False
    )


def find_transform(structure, base_hall: int, target_hall: int):
    base = operations(base_hall)
    target = operations(target_hall)
    if base is None or target is None:
        return None
    if len(base[0]) != len(target[0]):
        return None
    for p in signed_permutations():
        shift = find_shift(base, target, p)
        if shift is None:
            continue
        candidate = transform(structure, p, shift)
        import spglib

        dataset = spglib.get_symmetry_dataset(
            (candidate.lattice.matrix, candidate.frac_coords, candidate.atomic_numbers),
            symprec=1e-5,
        )
        if dataset is None:
            continue
        detected = {
            (tuple(int(value) for value in rotation.flatten()), tuple(np.round(translation % 1.0, 6)))
            for rotation, translation in zip(dataset.rotations, dataset.translations)
        }
        wanted = {
            (tuple(int(value) for value in rotation.flatten()), tuple(np.round(translation % 1.0, 6)))
            for rotation, translation in zip(target[0], target[1])
        }
        if int(dataset.number) == int(spglib.get_spacegroup_type(target_hall).number) and detected == wanted:
            return candidate
    return None
