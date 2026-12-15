"""Crystal-graph images on cubic and non-cubic cells (Task 24.13.7)."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

xtalforge = pytest.importorskip("xtalforge")
symbols = pytest.importorskip("ase.data").chemical_symbols

ROOT = Path(__file__).parents[3]
FIXTURE = ROOT / "tests" / "reference" / "materials" / "graphs.json"
CAMPAIGN = ROOT / "tests" / "reference" / "materials" / "graphs_campaign.json"


def _periodic_distance(lattice, first, second) -> float:
    delta = np.asarray(second, dtype=float) - np.asarray(first, dtype=float)
    delta -= np.round(delta)
    return float(np.linalg.norm(delta @ np.asarray(lattice, dtype=float)))


def _find(atomic_numbers, positions, lattice, element, frac):
    candidates = [
        index
        for index, number in enumerate(atomic_numbers)
        if symbols[number] == element
    ]
    return min(
        candidates,
        key=lambda index: _periodic_distance(lattice, positions[index], frac),
    )


def test_crystal_graph_edges_match_pymatgen_on_every_cell() -> None:
    document = json.loads(FIXTURE.read_text(encoding="utf-8"))
    tolerance = document["tolerances"]["distance_A"]
    compared = 0
    for case in document["cases"]:
        text = (ROOT / case["file"]).read_text(encoding="utf-8")
        cutoff = case["cutoff"]
        arrays = xtalforge.crystal_graph_arrays(text, cutoff)
        numeric = xtalforge.crystal_graph_numpy(text, cutoff)
        edge_index = np.asarray(arrays["edge_index"])
        edge_images = np.asarray(arrays["edge_images"])
        distances = np.asarray(arrays["distances"])
        assert np.array_equal(edge_index, numeric["edge_index"])
        assert np.array_equal(edge_images, numeric["edge_images"])
        assert np.allclose(distances, numeric["distances"], atol=0.0)
        assert len(edge_index) == case["n_edges"]
        lattice = np.asarray(arrays["lattice"], dtype=float)
        positions = np.asarray(arrays["positions"], dtype=float)
        atomic_numbers = arrays["atomic_numbers"]
        for edge in case["edges"]:
            source = _find(
                atomic_numbers, positions, lattice, edge["from"][0], edge["from"][1]
            )
            target = _find(
                atomic_numbers, positions, lattice, edge["to"][0], edge["to"][1]
            )
            image = np.asarray(edge["image"], dtype=int)
            matched = False
            for first, second, offset, distance in zip(
                edge_index[:, 0],
                edge_index[:, 1],
                edge_images,
                distances,
            ):
                if (
                    first == source
                    and second == target
                    and np.array_equal(offset, image)
                    and abs(distance - edge["distance"]) <= tolerance
                ) or (
                    first == target
                    and second == source
                    and np.array_equal(offset, -image)
                    and abs(distance - edge["distance"]) <= tolerance
                ):
                    matched = True
                    break
            assert matched, f"{case['file']}: missing {source}->{target} {image}"
        compared += 1
    assert compared == 5


def _digest(edges: dict) -> str:
    hasher = hashlib.sha256()
    for i, j, image in sorted(edges):
        hasher.update(f"{i},{j},{image[0]},{image[1]},{image[2]}\n".encode())
    return hasher.hexdigest()


def _compare(reference: dict, actual: dict) -> tuple[int, int, float]:
    missing = len(set(actual) - set(reference))
    extra = len(set(reference) - set(actual))
    error = max(
        (abs(reference[key] - actual[key]) for key in set(reference) & set(actual)),
        default=0.0,
    )
    return missing, extra, float(error)


def test_crystal_graph_campaign_matches_pymatgen_and_ase() -> None:
    from ase import Atoms
    from ase.data import chemical_symbols
    from ase.neighborlist import neighbor_list
    from pymatgen.core import Structure

    document = json.loads(CAMPAIGN.read_text(encoding="utf-8"))
    tolerance = document["tolerances"]["distance_A"]
    assert document["tool_versions"]["pymatgen"] == "2026.10.24"
    assert document["tool_versions"]["ase"] == "3.29.0"
    assert len(document["cases"]) == 90
    compared = 0
    skipped = 0
    zero_distance_cases = 0
    for case in document["cases"]:
        text = (ROOT / case["file"]).read_text(encoding="utf-8")
        if case["status"] == "read_failed":
            with pytest.raises(Exception):
                xtalforge.crystal_graph_arrays(text, 4.5, format_hint="cif")
            skipped += 1
            continue
        assert case["status"] == "ok"
        cutoff = case["cutoff"]
        graph = xtalforge.crystal_graph_arrays(text, cutoff, format_hint="cif")
        numbers = [int(value) for value in graph["atomic_numbers"]]
        positions = np.asarray(graph["positions"], dtype=float)
        lattice = np.asarray(graph["lattice"], dtype=float)
        edge_index = np.asarray(graph["edge_index"], dtype=int)
        images = np.asarray(graph["edge_images"], dtype=int)
        distances = np.asarray(graph["distances"], dtype=float)
        assert edge_index.shape[0] == case["edges"]
        ours = {
            (int(source), int(target), tuple(int(part) for part in image)): float(distance)
            for source, target, image, distance in zip(
                edge_index[:, 0], edge_index[:, 1], images, distances
            )
        }
        ours_nonzero = {key: value for key, value in ours.items() if value > 0.0}
        zero_distance = len(ours) - len(ours_nonzero)
        assert zero_distance == case["zero_distance_edges"]
        if zero_distance:
            zero_distance_cases += 1
        assert _digest(ours_nonzero) == case["edge_set_sha256"]

        species = [chemical_symbols[number] for number in numbers]
        structure = Structure(
            lattice=lattice,
            species=species,
            coords=positions,
            coords_are_cartesian=False,
        )
        pymatgen = {}
        for index, neighbors in enumerate(structure.get_all_neighbors(cutoff)):
            for neighbor in neighbors:
                key = (
                    index,
                    int(neighbor.index),
                    tuple(int(part) for part in neighbor.image),
                )
                distance = float(neighbor.nn_distance)
                if distance > 0.0:
                    pymatgen[key] = distance
        atoms = Atoms(
            numbers=numbers,
            scaled_positions=positions,
            cell=lattice,
            pbc=True,
        )
        ii, jj, shifts, ase_distances = neighbor_list(
            "ijSd", atoms, cutoff, self_interaction=False
        )
        ase = {
            (int(i), int(j), tuple(int(part) for part in shift)): float(distance)
            for i, j, shift, distance in zip(ii, jj, shifts, ase_distances)
            if float(distance) > 0.0
        }
        assert len(pymatgen) == case["pymatgen_edges"]
        assert len(ase) + zero_distance == case["ase_edges"]
        pm_missing, pm_extra, pm_error = _compare(pymatgen, ours_nonzero)
        ase_missing, ase_extra, ase_error = _compare(ase, ours_nonzero)
        assert (pm_missing, pm_extra, ase_missing, ase_extra) == (
            case["pymatgen_missing"],
            case["pymatgen_extra"],
            case["ase_missing"],
            case["ase_extra"],
        )
        assert (pm_missing, pm_extra, ase_missing, ase_extra) == (0, 0, 0, 0), case["file"]
        assert max(pm_error, ase_error) <= tolerance, case["file"]
        assert max(pm_error, ase_error) == pytest.approx(case["max_distance_error"], abs=1e-12)
        compared += 1
    assert compared == 89
    assert skipped == 1
    assert zero_distance_cases == 1
