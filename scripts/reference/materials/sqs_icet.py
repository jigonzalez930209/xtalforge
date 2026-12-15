"""Special quasirandom structure correlations against icet (Task 24.6.5)."""

from __future__ import annotations

import argparse
import itertools
import math
import sys
from pathlib import Path

import numpy as np

_REFERENCE_DIR = str(Path(__file__).resolve().parents[1])
sys.path.insert(0, _REFERENCE_DIR)
import common  # noqa: E402

sys.path.remove(_REFERENCE_DIR)

TOLERANCES = {"correlation_absolute": 1e-10, "objective_absolute": 1e-12}
FCC_CIF = """data_fcc
_cell_length_a 2.8284271247461903
_cell_length_b 2.8284271247461903
_cell_length_c 2.8284271247461903
_cell_angle_alpha 60
_cell_angle_beta 60
_cell_angle_gamma 60
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Na1 Na 0 0 0 0.5
K1 K 0 0 0 0.5
"""
TWO_CIF = """data_two
_cell_length_a 4.0
_cell_length_b 4.0
_cell_length_c 4.0
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
C1 C 0 0 0 0.5
N1 N 0 0 0 0.5
H1 H 0.5 0.5 0.5 0.5
Li1 Li 0.5 0.5 0.5 0.5
"""


def minimum_distance(first, second, matrix):
    delta = [second[axis] - first[axis] for axis in range(3)]
    best = math.inf
    for shift in itertools.product((-1, 0, 1), repeat=3):
        point = [delta[axis] + shift[axis] for axis in range(3)]
        cart = [sum(point[k] * matrix[k][j] for k in range(3)) for j in range(3)]
        best = min(best, math.sqrt(sum(value * value for value in cart)))
    return best


def quantise(value, tolerance):
    return int(math.floor(value / tolerance + 0.5))


def binary_objective(matrix, positions, elements, cutoff):
    count = len(positions)
    shells = {}
    for first in range(count):
        for second in range(first + 1, count):
            distance = minimum_distance(positions[first], positions[second], matrix)
            if distance > cutoff or distance < 1e-9:
                continue
            key = int(math.floor(distance * 100.0 + 0.5))
            shells.setdefault(key, []).append((first, second, distance))
    first_shell = None
    objective = 0.0
    for key in sorted(shells):
        members = shells[key]
        if first_shell is None:
            first_shell = members
        correlation = sum(
            1.0 if elements[i] == elements[j] else -1.0 for i, j, _ in members
        ) / len(members)
        objective += (1.0 + 0.0) * correlation * correlation
    adjacency = {index: set() for index in range(count)}
    for first, second, _ in first_shell or []:
        adjacency[first].add(second)
        adjacency[second].add(first)
    triples = set()
    for first in range(count):
        for second in adjacency[first]:
            for third in adjacency[first] & adjacency[second]:
                if first < second < third:
                    triples.add((first, second, third))
    triplet = 0.0
    if triples:
        def sign(index):
            return 1.0 if elements[index] == "Na" else -1.0

        triplet = sum(
            sign(i) * sign(j) * sign(k) for i, j, k in triples
        ) / len(triples)
    return objective + 0.25 * triplet * triplet


def active_value(element):
    if element in ("C", "H"):
        return 0.5
    if element in ("N", "Li"):
        return -0.5
    raise ValueError(element)


def multicomponent_objective(matrix, positions, elements, cutoff, max_order, weights):
    count = len(positions)
    values = [active_value(element) for element in elements]
    distances = [
        [minimum_distance(positions[i], positions[j], matrix) for j in range(count)]
        for i in range(count)
    ]
    shells = {2: {}, 3: {}, 4: {}}
    for first in range(count):
        for second in range(first + 1, count):
            if distances[first][second] > cutoff:
                continue
            shells[2].setdefault(
                (quantise(distances[first][second], 0.1),), []
            ).append((first, second))
            if max_order < 3:
                continue
            for third in range(second + 1, count):
                if (
                    distances[first][third] > cutoff
                    or distances[second][third] > cutoff
                ):
                    continue
                key = tuple(
                    quantise(value, 0.1)
                    for value in sorted(
                        (
                            distances[first][second],
                            distances[first][third],
                            distances[second][third],
                        )
                    )
                )
                shells[3].setdefault(key, []).append((first, second, third))
                if max_order < 4:
                    continue
                for fourth in range(third + 1, count):
                    if (
                        distances[first][fourth] > cutoff
                        or distances[second][fourth] > cutoff
                        or distances[third][fourth] > cutoff
                    ):
                        continue
                    values4 = sorted(
                        (
                            distances[first][second],
                            distances[first][third],
                            distances[first][fourth],
                            distances[second][third],
                            distances[second][fourth],
                            distances[third][fourth],
                        )
                    )
                    key4 = tuple(quantise(value, 0.1) for value in values4)
                    shells[4].setdefault(key4, []).append(
                        (first, second, third, fourth)
                    )
    objective = 0.0
    for order, weight in zip((2, 3, 4), weights):
        for key in sorted(shells[order]):
            members = shells[order][key]
            total = 0.0
            for cluster in members:
                product = 1.0
                for index in cluster:
                    product *= values[index]
                total += product
            correlation = total / len(members)
            objective += weight * correlation * correlation
    return objective


def binary_case():
    import xtalforge
    from ase import Atoms
    from icet import ClusterSpace
    from icet.tools.structure_generation import generate_sqs_by_enumeration

    result = xtalforge.special_quasirandom(
        FCC_CIF, supercell=(2, 2, 2), seed=11, cutoff=4.3, iterations=20_000
    )
    matrix = np.asarray(result["lattice"]["matrix"], dtype=float)
    positions = [site["frac"] for site in result["sites"]]
    elements = [site["element"] for site in result["sites"]]
    primitive = Atoms(
        "Na", scaled_positions=[[0.0, 0.0, 0.0]], cell=matrix / 2.0, pbc=True
    )
    cluster_space = ClusterSpace(
        primitive, cutoffs=[4.3, 3.0], chemical_symbols=["Na", "K"]
    )
    structure = Atoms(
        symbols=elements, scaled_positions=positions, cell=matrix, pbc=True
    )
    vector = cluster_space.get_cluster_vector(structure)
    orbits = cluster_space.as_list
    pair_values = [
        float(vector[index])
        for index, orbit in enumerate(orbits)
        if orbit["order"] == 2
    ]
    triplet_values = [
        float(vector[index])
        for index, orbit in enumerate(orbits)
        if orbit["order"] == 3
    ]
    icet_sqs = generate_sqs_by_enumeration(
        cluster_space,
        max_size=8,
        target_concentrations={"A": {"Na": 0.5, "K": 0.5}},
        include_smaller_cells=False,
    )
    icet_objective = binary_objective(
        np.asarray(icet_sqs.cell.array, dtype=float),
        icet_sqs.get_scaled_positions(),
        icet_sqs.get_chemical_symbols(),
        4.3,
    )
    return {
        "kind": "binary",
        "name": "fcc-binary",
        "cif": FCC_CIF,
        "supercell": [2, 2, 2],
        "seed": 11,
        "cutoff": 4.3,
        "iterations": 20_000,
        "icet_cutoffs": [4.3, 3.0],
        "xtalforge_pair_correlations": [
            float(shell["correlation"]) for shell in result["shells"]
        ],
        "xtalforge_triplet_correlation": float(result["triplet_correlation"]),
        "xtalforge_objective": float(result["objective"]),
        "icet_cluster_vector": [float(value) for value in vector],
        "icet_pair_correlations": pair_values,
        "icet_triplet_correlations": triplet_values,
        "icet_objective": float(icet_objective),
    }


def multicomponent_case():
    import xtalforge
    from ase import Atoms
    from icet import ClusterSpace
    from icet.tools.structure_generation import generate_sqs_by_enumeration

    result = xtalforge.multicomponent_sqs(
        TWO_CIF,
        supercell=(2, 2, 2),
        seed=17,
        cutoff=4.5,
        iterations=300,
        max_order=3,
    )
    matrix = np.asarray(result["lattice"]["matrix"], dtype=float)
    positions = [site["frac"] for site in result["sites"]]
    elements = [site["element"] for site in result["sites"]]
    primitive = Atoms(
        ["C", "H"],
        scaled_positions=[[0.0, 0.0, 0.0], [0.5, 0.5, 0.5]],
        cell=[4.0, 4.0, 4.0],
        pbc=True,
    )
    cluster_space = ClusterSpace(
        primitive,
        cutoffs=[4.5, 4.5],
        chemical_symbols=[["C", "N"], ["H", "Li"]],
    )
    structure = Atoms(
        symbols=elements, scaled_positions=positions, cell=matrix, pbc=True
    )
    vector = cluster_space.get_cluster_vector(structure)
    icet_sqs = generate_sqs_by_enumeration(
        cluster_space,
        max_size=8,
        target_concentrations={
            "A": {"C": 0.5, "N": 0.5},
            "B": {"H": 0.5, "Li": 0.5},
        },
        include_smaller_cells=False,
    )
    icet_objective = multicomponent_objective(
        np.asarray(icet_sqs.cell.array, dtype=float),
        icet_sqs.get_scaled_positions(),
        icet_sqs.get_chemical_symbols(),
        4.5,
        3,
        (1.0, 0.25, 0.1),
    )
    return {
        "kind": "multicomponent",
        "name": "two-sublattice-binary",
        "cif": TWO_CIF,
        "supercell": [2, 2, 2],
        "seed": 17,
        "cutoff": 4.5,
        "iterations": 300,
        "max_order": 3,
        "icet_cutoffs": [4.5, 4.5],
        "xtalforge_pair_correlations": [
            float(shell["correlation"]) for shell in result["pair_shells"]
        ],
        "xtalforge_triplet_correlations": [
            float(shell["correlation"]) for shell in result["triplet_shells"]
        ],
        "xtalforge_objective": float(result["objective"]),
        "icet_cluster_vector": [float(value) for value in vector],
        "icet_objective": float(icet_objective),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [binary_case(), multicomponent_case()]
    document = common.envelope(
        generator="scripts/reference/materials/sqs_icet.py",
        command="python scripts/reference/materials/sqs_icet.py",
        inputs=[],
        tool_versions=common.versions("ase", "icet", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "sqs_icet", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
