"""Crystal-graph campaign over the catalogue and CoRE subset (Task 24.13.1)."""

from __future__ import annotations

import argparse
import glob
import hashlib
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

ROOT = common.ROOT
CUTOFF = 4.5
TOLERANCES = {"distance_A": 1e-9}
SKIP_READ = {"tests/corpus/edge/malformed.cif"}


def digest(edges: dict[tuple[int, int, tuple[int, int, int]], float]) -> str:
    hasher = hashlib.sha256()
    for i, j, image in sorted(edges):
        hasher.update(f"{i},{j},{image[0]},{image[1]},{image[2]}\n".encode())
    return hasher.hexdigest()


def compare(
    reference: dict[tuple[int, int, tuple[int, int, int]], float],
    actual: dict[tuple[int, int, tuple[int, int, int]], float],
) -> tuple[int, int, float]:
    missing = len(set(actual) - set(reference))
    extra = len(set(reference) - set(actual))
    common_keys = set(reference) & set(actual)
    error = max((abs(reference[key] - actual[key]) for key in common_keys), default=0.0)
    return missing, extra, float(error)


def case(path: Path) -> dict:
    from ase import Atoms
    from ase.data import chemical_symbols
    from ase.neighborlist import neighbor_list
    from pymatgen.core import Structure

    import xtalforge

    relative = path.relative_to(ROOT).as_posix()
    text = path.read_text(encoding="utf-8")
    try:
        graph = xtalforge.crystal_graph_arrays(text, CUTOFF)
    except Exception as error:  # noqa: BLE001 - a malformed CIF is a case
        return {
            "file": relative,
            "status": "read_failed",
            "error": str(error),
        }
    numbers = [int(value) for value in graph["atomic_numbers"]]
    positions = np.asarray(graph["positions"], dtype=float)
    lattice = np.asarray(graph["lattice"], dtype=float)
    edge_index = np.asarray(graph["edge_index"], dtype=int)
    images = np.asarray(graph["edge_images"], dtype=int)
    distances = np.asarray(graph["distances"], dtype=float)
    ours = {
        (int(from_), int(to), tuple(int(part) for part in image)): float(distance)
        for from_, to, image, distance in zip(
            edge_index[:, 0], edge_index[:, 1], images, distances
        )
    }
    species = [chemical_symbols[number] for number in numbers]
    structure = Structure(
        lattice=lattice,
        species=species,
        coords=positions,
        coords_are_cartesian=False,
    )
    pymatgen: dict[tuple[int, int, tuple[int, int, int]], float] = {}
    for index, neighbors in enumerate(structure.get_all_neighbors(CUTOFF)):
        for neighbor in neighbors:
            pymatgen[
                (
                    index,
                    int(neighbor.index),
                    tuple(int(part) for part in neighbor.image),
                )
            ] = float(neighbor.nn_distance)
    atoms = Atoms(
        numbers=numbers,
        scaled_positions=positions,
        cell=lattice,
        pbc=True,
    )
    ii, jj, shifts, ase_distances = neighbor_list(
        "ijSd", atoms, CUTOFF, self_interaction=False
    )
    ase: dict[tuple[int, int, tuple[int, int, int]], float] = {
        (int(i), int(j), tuple(int(part) for part in shift)): float(distance)
        for i, j, shift, distance in zip(ii, jj, shifts, ase_distances)
    }
    pymatgen_nonzero = {
        key: value for key, value in pymatgen.items() if value > 0.0
    }
    ase_nonzero = {key: value for key, value in ase.items() if value > 0.0}
    ours_nonzero = {key: value for key, value in ours.items() if value > 0.0}
    pm_missing, pm_extra, pm_error = compare(pymatgen_nonzero, ours_nonzero)
    ase_missing, ase_extra, ase_error = compare(ase_nonzero, ours_nonzero)
    return {
        "file": relative,
        "status": "ok",
        "cutoff": CUTOFF,
        "atoms": len(numbers),
        "edges": len(ours),
        "zero_distance_edges": len(ours) - len(ours_nonzero),
        "pymatgen_edges": len(pymatgen_nonzero),
        "ase_edges": len(ase),
        "edge_set_sha256": digest(ours_nonzero),
        "pymatgen_missing": pm_missing,
        "pymatgen_extra": pm_extra,
        "ase_missing": ase_missing,
        "ase_extra": ase_extra,
        "max_distance_error": max(pm_error, ase_error),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    files = sorted(
        Path(path)
        for path in glob.glob(str(ROOT / "tests/corpus/**/*.cif"), recursive=True)
        + glob.glob(str(ROOT / "tests/external/core_mof/*.cif"))
    )
    cases = [case(path) for path in files]
    document = common.envelope(
        generator="scripts/reference/materials/graph_campaign.py",
        command="python scripts/reference/materials/graph_campaign.py",
        inputs=files,
        tool_versions=common.versions("pymatgen", "ase", "xtalforge"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish(
        "materials", "graphs_campaign", document, check=arguments.check
    )


if __name__ == "__main__":
    raise SystemExit(main())
