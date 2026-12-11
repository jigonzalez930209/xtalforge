"""Mesh export round trips through trimesh (Task 24.2.10)."""

from __future__ import annotations

import io
import math

import pytest
import trimesh

xtalforge = pytest.importorskip("xtalforge")

ONE_ATOM = "1\nC\nC 0 0 0\n"
TWO_ATOMS = "2\nC2\nC 0 0 0\nC 1.2 0 0\n"
NACL = (
    __import__("pathlib").Path(__file__).resolve().parents[3]
    / "tests"
    / "corpus"
    / "simple"
    / "NaCl.cif"
).read_text(encoding="utf-8")


def stl_mesh(text: str):
    return trimesh.load(
        io.BytesIO(text.encode()), file_type="stl", force="mesh"
    )


def obj_mesh(text: str):
    return trimesh.load(
        io.BytesIO(text.encode()), file_type="obj", force="mesh"
    )


def relative(actual: float, expected: float) -> float:
    return abs(actual - expected) / abs(expected)


def test_single_atom_sphere_is_watertight_and_analytical() -> None:
    radius = 0.35 * xtalforge.element_info("C")["vdw_radius"]
    mesh = stl_mesh(xtalforge.mesh_stl(ONE_ATOM, "ball-stick", 1.0))
    assert mesh.is_watertight
    assert relative(mesh.volume, 4.0 / 3.0 * radius**3) <= 1e-6
    assert relative(mesh.area, 4.0 * math.sqrt(3.0) * radius**2) <= 1e-6
    obj = obj_mesh(xtalforge.mesh_obj(ONE_ATOM, "ball-stick", 1.0))
    assert obj.is_watertight
    assert relative(obj.volume, mesh.volume) <= 1e-6
    assert relative(obj.area, mesh.area) <= 1e-6


def test_single_bond_prism_is_watertight_and_analytical() -> None:
    radius = 0.02
    length = 1.2
    mesh = stl_mesh(xtalforge.mesh_stl(TWO_ATOMS, "wireframe", 1.0))
    assert mesh.is_watertight
    assert relative(abs(mesh.volume), 4.0 * radius**2 * length) <= 1e-6
    assert relative(mesh.area, 8.0 * radius**2 + 8.0 * radius * length) <= 1e-6


def test_gltf_parses_with_trimesh() -> None:
    scene = trimesh.load(
        io.StringIO(xtalforge.mesh_gltf(ONE_ATOM, "ball-stick", 1.0)),
        file_type="gltf",
    )
    geometry = next(iter(scene.geometry.values()))
    radius = 0.35 * xtalforge.element_info("C")["vdw_radius"]
    assert geometry.is_watertight
    assert relative(geometry.volume, 4.0 / 3.0 * radius**3) <= 1e-5
    assert relative(geometry.area, 4.0 * math.sqrt(3.0) * radius**2) <= 1e-5


def test_real_structure_stl_round_trips_face_count() -> None:
    text = xtalforge.mesh_stl(NACL, "space-fill", 1.0)
    mesh = stl_mesh(text)
    assert len(mesh.faces) == text.count("facet normal")
    assert mesh.area > 0.0
    assert abs(mesh.volume) > 0.0
