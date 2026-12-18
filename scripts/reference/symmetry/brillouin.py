"""Brillouin zones and band paths for the 14 Bravais variants (Task 24.3.6).

The zone reference is the central Voronoi cell of the primitive reciprocal
lattice (SciPy). The band-path references are pymatgen's Setyawan-Curtarolo
table and seekpath's HPKOT table. pymatgen is compared label by label; seekpath
is compared on the normalized labels that the two naming schemes share.
"""

from __future__ import annotations

import argparse
import io
import sys
import warnings
from pathlib import Path

import numpy as np
import scipy.spatial

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CASES = [
    ("cP", "tests/corpus/simple/CsCl.cif"),
    ("cF", "tests/corpus/simple/Si.cif"),
    ("cI", "tests/materials/fe.cif"),
    ("hP", "tests/materials/quartz.cif"),
    ("hR", "tests/materials/al2o3.cif"),
    ("mC", "tests/materials/gypsum.cif"),
    ("mP", "tests/materials/paracetamol.cif"),
    ("oP", "tests/materials/catio3.cif"),
    ("tI", "tests/materials/anatase.cif"),
    ("tP", "tests/materials/rutile.cif"),
]
SYNTHETIC = {
    "oC": ([[4.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 6.0]], [[0, 0, 0], [0.5, 0.5, 0]]),
    "oF": (
        [[4.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 6.0]],
        [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]],
    ),
    "oI": (
        [[4.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 6.0]],
        [[0, 0, 0], [0.5, 0.5, 0.5]],
    ),
    "aP": (None, [[0, 0, 0]]),
}
TOLERANCES = {"zone_relative": 1e-10, "point_A": 1e-6, "count_exact": 0.5}
DIRECTORY = common.ROOT / "tests" / "reference" / "symmetry" / "brillouin"


def normalize(label: str) -> str:
    label = label.replace("\\Gamma", "G").replace("GAMMA", "G")
    label = label.replace("\\Sigma1", "S1").replace("\\Sigma", "S")
    return label.replace("_", "")


def synthetic_texts() -> dict[str, str]:
    import tempfile

    import ase
    import ase.io
    from ase.geometry import cellpar_to_cell

    texts = {}
    with tempfile.TemporaryDirectory() as directory:
        for name, (cell, positions) in SYNTHETIC.items():
            if cell is None:
                cell = cellpar_to_cell([4.0, 5.0, 6.0, 80.0, 85.0, 95.0])
            atoms = ase.Atoms(
                "Si" * len(positions), scaled_positions=positions, cell=cell, pbc=True
            )
            path = Path(directory) / f"{name}.cif"
            ase.io.write(str(path), atoms, format="cif")
            texts[name] = path.read_text()
    return texts


def reference_zone(lattice: np.ndarray) -> dict:
    reciprocal = 2 * np.pi * np.linalg.inv(lattice).T
    vectors = [[0.0, 0.0, 0.0]]
    for h in range(-2, 3):
        for k in range(-2, 3):
            for l in range(-2, 3):
                if h == 0 and k == 0 and l == 0:
                    continue
                vectors.append([h, k, l] @ reciprocal)
    diagram = scipy.spatial.Voronoi(np.array(vectors))
    region = [index for index in diagram.regions[diagram.point_region[0]] if index >= 0]
    vertices = diagram.vertices[region]
    hull = scipy.spatial.ConvexHull(vertices)
    faces = sum(
        1
        for (first, second), ridge in zip(
            diagram.ridge_points, diagram.ridge_vertices, strict=True
        )
        if 0 in (first, second) and -1 not in ridge
    )
    volume = float(hull.volume)
    expected = (2 * np.pi) ** 3 / abs(np.linalg.det(lattice))
    assert abs(volume - expected) / expected < 1e-10
    return {
        "volume": volume,
        "vertices": len(region),
        "faces": faces,
        "edges": len(region) + faces - 2,
    }


def band_paths(atoms, structure) -> tuple[dict, dict]:
    import seekpath
    from pymatgen.symmetry.bandstructure import HighSymmKpath

    cell = (
        np.array(atoms.cell),
        atoms.get_scaled_positions(wrap=True),
        atoms.get_atomic_numbers(),
    )
    pymatgen = HighSymmKpath(structure)
    points = {
        normalize(label): [float(value) for value in vector]
        for label, vector in pymatgen.kpath["kpoints"].items()
    }
    path = [
        [normalize(label) for label in segment]
        for segment in pymatgen.kpath["path"]
    ]
    seek = seekpath.get_explicit_k_path(cell, with_time_reversal=True)
    primitive = np.array(seek["primitive_lattice"])
    reciprocal = 2 * np.pi * np.linalg.inv(primitive).T
    seek_points = {
        normalize(label): [float(value) for value in np.array(vector) @ reciprocal]
        for label, vector in seek["point_coords"].items()
    }
    seek_path = [[normalize(label) for label in segment] for segment in seek["path"]]
    return (
        {"kpoints": points, "path": path},
        {
            "bravais": seek.get("bravais_lattice", ""),
            "kpoints": seek_points,
            "path": seek_path,
        },
    )


def build() -> tuple[list[dict], dict[str, str], list[Path]]:
    import ase.io
    import spglib
    from pymatgen.core import Structure

    warnings.filterwarnings("ignore")
    texts = synthetic_texts()
    cases = [(name, common.ROOT / relative, None) for name, relative in CASES]
    inputs = [path for _, path, _ in cases]
    for name, text in texts.items():
        cases.append((name, DIRECTORY / f"{name}.cif", text))
    records = []
    for name, path, text in cases:
        if text is None:
            atoms = ase.io.read(str(path))
            structure = Structure.from_file(str(path))
        else:
            atoms = ase.io.read(io.StringIO(text), format="cif")
            structure = Structure.from_str(text, fmt="cif")
        cell = (
            np.array(atoms.cell),
            atoms.get_scaled_positions(wrap=True),
            atoms.get_atomic_numbers(),
        )
        primitive = spglib.standardize_cell(cell, to_primitive=True, no_idealize=True)
        lattice = np.array(primitive[0])
        pymatgen, seekpath = band_paths(atoms, structure)
        records.append(
            {
                "name": name,
                "file": path.relative_to(common.ROOT).as_posix(),
                "bravais": name,
                "primitive_volume": abs(float(np.linalg.det(lattice))),
                "zone": reference_zone(lattice),
                "pymatgen": pymatgen,
                "seekpath": seekpath,
            }
        )
    return records, texts, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, texts, inputs = build()
    status = 0
    for name, text in texts.items():
        path = DIRECTORY / f"{name}.cif"
        if arguments.check:
            if not path.is_file() or path.read_text() != text:
                print(f"reference drift: {path.relative_to(common.ROOT)}", file=sys.stderr)
                status = 1
        else:
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text)
    document = common.envelope(
        generator="scripts/reference/symmetry/brillouin.py",
        command="python scripts/reference/symmetry/brillouin.py",
        inputs=inputs,
        tool_versions=common.versions(
            "spglib", "ase", "pymatgen", "seekpath", "scipy", "numpy"
        ),
        tolerances=TOLERANCES,
        cases=cases,
    )
    finished = common.finish("symmetry", "brillouin", document, check=arguments.check)
    return status or finished


if __name__ == "__main__":
    raise SystemExit(main())
