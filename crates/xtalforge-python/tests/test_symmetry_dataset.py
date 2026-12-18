"""spglib-shaped dataset adapter against spglib (Task 24.3.1)."""

from __future__ import annotations

from pathlib import Path

import pytest

spglib = pytest.importorskip("spglib")
xtalforge = pytest.importorskip("xtalforge")

SI = (
    Path(__file__).resolve().parents[3] / "tests" / "corpus" / "simple" / "Si.cif"
).read_text(encoding="utf-8")
QUARTZ = (
    Path(__file__).resolve().parents[3]
    / "tests"
    / "corpus"
    / "simple"
    / "quartz.cif"
).read_text(encoding="utf-8")


def reference_cell(text: str):
    data = xtalforge.to_p1(text)
    numbers = [int(xtalforge.element_info(site["element"])["z"]) for site in data["sites"]]
    return (
        [row for row in data["lattice"]["matrix"]],
        [site["frac"] for site in data["sites"]],
        numbers,
    )


def labels(values):
    mapping = {}
    return [mapping.setdefault(value, len(mapping)) for value in values]


@pytest.mark.parametrize("text", [SI, QUARTZ])
def test_get_symmetry_dataset_matches_spglib(text: str) -> None:
    ours = xtalforge.get_symmetry_dataset(text, symprec=1e-5)
    cell = reference_cell(text)
    reference = spglib.get_symmetry_dataset(cell, symprec=1e-5)
    assert reference is not None
    assert ours["number"] == reference.number
    assert ours["hall_number"] == reference.hall_number
    assert ours["international"] == str(reference.international).replace(" ", "")
    assert ours["choice"] == str(reference.choice)
    assert ours["pointgroup"] == str(reference.pointgroup)
    assert len(ours["rotations"]) == len(reference.rotations)
    assert len(ours["translations"]) == len(reference.translations)
    assert labels(ours["equivalent_atoms"]) == labels(
        [int(value) for value in reference.equivalent_atoms]
    )
    assert list(ours["wyckoffs"]) == [str(value) for value in reference.wyckoffs]
    assert list(ours["site_symmetry_symbols"]) == [
        str(value) for value in reference.site_symmetry_symbols
    ]
    import numpy as np

    def distances(types, positions, lattice):
        matrix = np.array(lattice, dtype=float)
        values = []
        for i in range(len(types)):
            for j in range(i + 1, len(types)):
                delta = np.array(positions[i]) - np.array(positions[j])
                best = min(
                    np.linalg.norm((delta + [u, v, w]) @ matrix)
                    for u in (-1, 0, 1)
                    for v in (-1, 0, 1)
                    for w in (-1, 0, 1)
                )
                values.append(
                    (
                        min(int(types[i]), int(types[j])),
                        max(int(types[i]), int(types[j])),
                        float(best),
                    )
                )
        return sorted(values)

    ours_distances = distances(
        ours["std_types"], ours["std_positions"], ours["std_lattice"]
    )
    reference_distances = distances(
        [int(value) for value in reference.std_types],
        reference.std_positions,
        reference.std_lattice,
    )
    assert len(ours_distances) == len(reference_distances)
    for first, second in zip(ours_distances, reference_distances):
        assert first[:2] == second[:2]
        assert first[2] == pytest.approx(second[2], abs=1e-5)
    assert ours["std_mapping_to_primitive"] == []
