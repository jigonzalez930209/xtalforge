"""Independent Phase 9 references for the browser playground (Task 9.7.2)."""

from __future__ import annotations

import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[3]
RDF_R_MAX = 6.0
RDF_BIN = 0.1


def _ase_atoms(cif: Path):
    from ase import Atoms
    from pymatgen.io.cif import CifParser

    structure = CifParser.from_str(cif.read_text()).parse_structures(primitive=False)[0]
    return Atoms(
        [site.specie.symbol for site in structure],
        scaled_positions=structure.frac_coords,
        cell=structure.lattice.matrix,
        pbc=True,
    )


def matching_reference() -> dict[str, object]:
    from pymatgen.analysis.structure_matcher import StructureMatcher
    from pymatgen.io.cif import CifParser

    first = CifParser.from_str(
        (ROOT / "tests/materials/variants/si/source.cif").read_text()
    ).parse_structures(primitive=False)[0]
    second_path = ROOT / "tests/materials/variants/si/origin_shift.cif"
    second = CifParser.from_str(second_path.read_text()).parse_structures(primitive=False)[0]
    matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5.0)
    matched = bool(matcher.fit(first, second))
    rms = matcher.get_rms_dist(first, second)
    return {
        "matched": matched,
        "rms": float(rms[0]) if rms else None,
        "n_atoms": len(first.get_primitive_structure()),
    }


def voronoi_reference() -> dict[str, object]:
    from pymatgen.analysis.local_env import VoronoiNN
    from pymatgen.io.cif import CifParser

    structure = CifParser.from_str(
        (ROOT / "tests/corpus/simple/Si.cif").read_text()
    ).parse_structures(primitive=False)[0]
    finder = VoronoiNN(cutoff=6.0)
    volumes = []
    for index in range(len(structure)):
        polyhedra = finder.get_voronoi_polyhedra(structure, index)
        volumes.append(sum(float(entry["volume"]) for entry in polyhedra.values()))
    return {
        "n_cells": len(volumes),
        "mean_volume": float(np.mean(volumes)),
        "min_volume": float(np.min(volumes)),
        "max_volume": float(np.max(volumes)),
        "total_volume": float(np.sum(volumes)),
    }


def coordination_reference() -> dict[str, object]:
    from ase.neighborlist import neighbor_list

    result = {}
    for name, cutoff in [("Si", 2.6), ("NaCl", 3.0)]:
        atoms = _ase_atoms(ROOT / f"tests/corpus/simple/{name}.cif")
        distances = np.asarray(neighbor_list("d", atoms, cutoff), dtype=float)
        result[name] = {
            "coordination": float(distances.size / len(atoms)),
            "cutoff": cutoff,
        }
    return result


def _rdf(cif: Path) -> dict[str, object]:
    from ase.neighborlist import neighbor_list

    atoms = _ase_atoms(cif)
    bins = int(math.ceil(RDF_R_MAX / RDF_BIN))
    distances = np.asarray(neighbor_list("d", atoms, RDF_R_MAX), dtype=float)
    histogram = np.zeros(bins)
    for distance in distances:
        if 0.0 < distance < RDF_R_MAX:
            histogram[int(distance / RDF_BIN)] += 1.0
    volume = float(np.linalg.det(atoms.cell.array))
    density = len(atoms) / volume
    g_r = []
    coordination = []
    running = 0.0
    for index in range(bins):
        lower = index * RDF_BIN
        upper = lower + RDF_BIN
        shell = 4.0 * math.pi / 3.0 * (upper**3 - lower**3)
        value = histogram[index] / (len(atoms) * density * shell)
        g_r.append(float(value))
        running += value * density * shell
        coordination.append(float(running))
    peak = next(
        index
        for index in range(1, len(g_r) - 1)
        if g_r[index] > 0.0
        and g_r[index] >= g_r[index - 1]
        and g_r[index] >= g_r[index + 1]
        and (index + 0.5) * RDF_BIN >= 1.5
    )
    return {
        "density": density,
        "first_peak": (peak + 0.5) * RDF_BIN,
        "first_peak_coordination": coordination[peak],
        "bins": bins,
    }


def rdf_reference() -> dict[str, object]:
    return {"Si": _rdf(ROOT / "tests/corpus/simple/Si.cif")}


def elastic_reference() -> dict[str, object]:
    from pymatgen.analysis.elasticity import ElasticTensor

    c11, c12, c44 = 165.7, 63.9, 79.6
    matrix = [[0.0] * 6 for _ in range(6)]
    for index in range(3):
        matrix[index][index] = c11
        for other in range(3):
            if other != index:
                matrix[index][other] = c12
    for index in range(3, 6):
        matrix[index][index] = c44
    tensor = ElasticTensor.from_voigt(matrix)
    return {
        "cubic_silicon": {
            "stiffness": matrix,
            "bulk_hill": float(tensor.k_vrh),
            "shear_hill": float(tensor.g_vrh),
            "young": float(tensor.y_mod) / 1e9,
            "poisson": float(tensor.homogeneous_poisson),
        }
    }


def wulff_reference() -> dict[str, object]:
    from pymatgen.analysis.wulff import WulffShape
    from pymatgen.core import Lattice

    shape = WulffShape(
        Lattice([[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 5.0]]),
        [(1, 0, 0)],
        [1.0],
    )
    return {"cube": {"volume": float(shape.volume), "surface_area": float(shape.surface_area)}}


def phase9_reference() -> dict[str, object]:
    return {
        "matching": matching_reference(),
        "voronoi": voronoi_reference(),
        "coordination": coordination_reference(),
        "rdf": rdf_reference(),
        "wulff": wulff_reference(),
        "elastic": elastic_reference(),
    }
