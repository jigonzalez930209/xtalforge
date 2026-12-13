"""Crystal-graph images on cubic and non-cubic cells (Task 24.13.7)."""

import json
from pathlib import Path

import numpy as np
import pytest

xtalforge = pytest.importorskip("xtalforge")
symbols = pytest.importorskip("ase.data").chemical_symbols

ROOT = Path(__file__).parents[3]
FIXTURE = ROOT / "tests" / "reference" / "materials" / "graphs.json"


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
