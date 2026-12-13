"""Integration tests for the Phase 6 carbon and polymer builders."""

import json
import math

import pytest
import xtalforge


def _coordination(structure: dict) -> list[int]:
    lattice = structure["lattice"]["matrix"]
    frac = [site["frac"] for site in structure["sites"]]
    degree = [0] * len(frac)
    for first in range(len(frac)):
        for second in range(first + 1, len(frac)):
            delta = [frac[second][axis] - frac[first][axis] for axis in range(3)]
            delta = [value - round(value) for value in delta]
            cart = [
                sum(delta[k] * lattice[k][axis] for k in range(3))
                for axis in range(3)
            ]
            distance = math.sqrt(sum(value * value for value in cart))
            if distance < 1.82:
                degree[first] += 1
                degree[second] += 1
    return [degree.count(value) for value in range(5)]


def test_schwarzite_coordination() -> None:
    for build, expected in [
        (xtalforge.build_ztc, [0, 0, 0, 282, 6]),
        (xtalforge.build_schwarzite, [0, 0, 0, 190, 2]),
    ]:
        structure = build()
        assert structure["n_sites"] == sum(expected)
        assert _coordination(structure) == expected


def test_twist_and_ribbon_formulas() -> None:
    twist = xtalforge.twist(1, 1, 21.786789, 2)
    assert twist["n_sites"] == 28
    document = json.loads(twist["json"])
    assert document["structure"]["metadata"]["twist_angle"] == pytest.approx(
        21.78678929826181, abs=1e-9
    )
    ribbon = xtalforge.ribbon(2, 3, 12.0)
    assert ribbon["n_sites"] == 12
    graphene = 1.42 * math.sqrt(3.0)
    assert ribbon["lattice"]["a"] == pytest.approx(graphene * 3.0, abs=1e-9)
    assert ribbon["lattice"]["b"] == pytest.approx(graphene * 2.0 + 12.0, abs=1e-9)


def _bond_distances(structure: dict) -> list[float]:
    points = [site["cart"] for site in structure["sites"]]
    distances = []
    for index, first in enumerate(points):
        for second in points[index + 1 :]:
            distances.append(math.dist(first, second))
    return distances


def test_fullerene_bond_lengths() -> None:
    c20 = xtalforge.build_c20()
    c20_bonds = _bond_distances(c20)
    assert sum(abs(distance - 1.450) < 1e-6 for distance in c20_bonds) == 30
    c60 = xtalforge.build_c60()
    c60_bonds = _bond_distances(c60)
    assert sum(abs(distance - 1.401) < 1e-6 for distance in c60_bonds) == 30
    assert sum(abs(distance - 1.458) < 1e-6 for distance in c60_bonds) == 60


def test_extra_builders_surface() -> None:
    c20 = xtalforge.build_c20()
    assert c20["n_sites"] == 20
    twist = xtalforge.twist(2, 2, 0.0, 2)
    assert twist["n_sites"] == 16
    ribbon = xtalforge.ribbon(2, 3, 12.0)
    assert ribbon["n_sites"] > 0
    ztc = xtalforge.build_ztc(samples=8, cell=12.0)
    assert ztc["n_sites"] > 0
    schwarz = xtalforge.build_schwarzite(samples=8, cell=12.0)
    assert schwarz["n_sites"] > 0
    polymer = xtalforge.build_polymer("C=C", 3)
    assert polymer["n_sites"] > 0
    assert polymer["steps"]
