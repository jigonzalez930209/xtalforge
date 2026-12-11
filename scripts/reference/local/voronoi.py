"""Ordinary and radical Voronoi references from Voro++ (Task 24.4.2).

The catalogue cell is expanded to P1, a 7x7x7 cluster of periodic images is
written to Voro++ 0.4.5, and the cells of the central images are recorded.
Voro++ is a non-periodic cluster here so triclinic cells work; the padding and
cluster are large enough that no central cell touches a wall (the generator
fails otherwise). Ordinary cells use no radii; radical cells use pymatgen's
atomic radii (1.0 A when the table has no value). Set ``VORO_BIN`` to the
``voro++`` executable before running.
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from pymatgen.core import Element, Structure

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

VARIANTS = common.ROOT / "tests" / "reference" / "materials" / "variants.json"
TOLERANCES = {
    "cell_volume_A3": 1e-4,
    "face_area_A2": 1e-4,
    "total_volume_relative": 1e-9,
}
CUTOFF = 10.0
CLUSTER = 3
PADDING = 10.0


def voro_binary() -> Path:
    configured = os.environ.get("VORO_BIN") or shutil.which("voro++")
    if not configured:
        raise SystemExit("set VORO_BIN to the voro++ 0.4.5 executable")
    path = Path(configured)
    if not path.is_file():
        raise SystemExit(f"voro++ executable not found at {path}")
    return path


def source_files() -> list[tuple[str, Path]]:
    cases = json.loads(VARIANTS.read_text())["cases"]
    return [
        (case["slug"], common.ROOT / case["file"])
        for case in cases
        if case["kind"] == "source"
    ]


def expanded(path: Path) -> Structure:
    return Structure.from_file(path)


def radii_for(structure: Structure) -> list[float]:
    values = []
    for site in structure:
        symbol = site.specie.symbol if hasattr(site.specie, "symbol") else str(site.specie)
        radius = Element(symbol).atomic_radius
        values.append(float(radius) if radius is not None else 1.0)
    return values


def cluster(structure: Structure, radii: list[float]) -> tuple[list[dict], np.ndarray]:
    matrix = np.array(structure.lattice.matrix)
    records = []
    points = []
    for i, j, k in np.ndindex(2 * CLUSTER + 1, 2 * CLUSTER + 1, 2 * CLUSTER + 1):
        translation = (i - CLUSTER, j - CLUSTER, k - CLUSTER)
        for index, (frac, radius) in enumerate(zip(structure.frac_coords, radii)):
            cartesian = frac @ matrix + np.array(translation) @ matrix
            records.append(
                {
                    "id": len(records),
                    "atom": index,
                    "translation": translation,
                    "radius": radius,
                }
            )
            points.append(cartesian)
    return records, np.array(points)


def run_voro(
    binary: Path,
    points: np.ndarray,
    radii: list[float],
    radical: bool,
) -> dict[int, tuple[float, dict[int, float]]]:
    lower = points.min(axis=0) - PADDING
    upper = points.max(axis=0) + PADDING
    with tempfile.TemporaryDirectory() as directory:
        source = Path(directory) / "points.txt"
        with source.open("w") as stream:
            for index, point in enumerate(points):
                line = f"{index} {point[0]:.12f} {point[1]:.12f} {point[2]:.12f}"
                if radical:
                    line += f" {radii[index]:.12f}"
                stream.write(line + "\n")
        arguments = [
            str(binary),
            "-o",
            "-c",
            "%i %v %s %n %f",
            *(
                f"{value:.12f}"
                for value in (lower[0], upper[0], lower[1], upper[1], lower[2], upper[2])
            ),
            str(source),
        ]
        if radical:
            arguments.insert(2, "-r")
        completed = subprocess.run(arguments, capture_output=True, text=True, check=False)
        if completed.returncode != 0:
            raise SystemExit(f"voro++ failed: {completed.stderr.strip()}")
        output = source.with_suffix(".txt.vol")
        lines = [line for line in output.read_text().splitlines() if line.strip()]
    cells = {}
    for line in lines:
        fields = line.split()
        identifier = int(fields[0])
        volume = float(fields[1])
        faces = int(fields[2])
        neighbours = [int(value) for value in fields[3 : 3 + faces]]
        areas = [float(value) for value in fields[3 + faces : 3 + 2 * faces]]
        cells[identifier] = (volume, dict(zip(neighbours, areas)))
    return cells


def cell_record(
    volume: float,
    faces: dict[int, float],
    records: list[dict],
    atom: int,
) -> dict:
    aggregated: dict[int, float] = {}
    for identifier, area in faces.items():
        if identifier < 0:
            continue
        neighbour = records[identifier]
        aggregated[neighbour["atom"]] = aggregated.get(neighbour["atom"], 0.0) + area
    return {
        "volume": volume,
        "faces": [[index, area] for index, area in sorted(aggregated.items())],
    }


def tessellate(
    structure: Structure,
    records: list[dict],
    points: np.ndarray,
    radii: list[float],
    binary: Path,
    radical: bool,
) -> list[dict]:
    cluster_radii = [record["radius"] for record in records]
    cells = run_voro(binary, points, cluster_radii, radical)
    central = [record for record in records if record["translation"] == (0, 0, 0)]
    output = []
    for record in central:
        if record["id"] not in cells:
            raise SystemExit(f"voro++ omitted central atom {record['atom']}")
        volume, faces = cells[record["id"]]
        if any(identifier < 0 for identifier in faces):
            raise SystemExit(
                f"central atom {record['atom']} touches a wall; increase PADDING or CLUSTER"
            )
        output.append(cell_record(volume, faces, records, record["atom"]))
    return output


def material(binary: Path, slug: str, path: Path) -> dict:
    structure = expanded(path)
    radii = radii_for(structure)
    records, points = cluster(structure, radii)
    entries = []
    for index, site in enumerate(structure):
        entries.append(
            {
                "element": site.specie.symbol if hasattr(site.specie, "symbol") else str(site.specie),
                "frac": [float(value) for value in structure.frac_coords[index]],
                "radius": radii[index],
            }
        )
    ordinary = tessellate(structure, records, points, radii, binary, radical=False)
    radical = tessellate(structure, records, points, radii, binary, radical=True)
    if len(ordinary) != len(structure) or len(radical) != len(structure):
        raise SystemExit(f"{slug}: expected {len(structure)} central cells")
    return {
        "slug": slug,
        "file": path.relative_to(common.ROOT).as_posix(),
        "lattice": [[float(value) for value in row] for row in structure.lattice.matrix],
        "volume": float(structure.volume),
        "sites": entries,
        "ordinary": ordinary,
        "radical": radical,
    }


def build() -> tuple[dict, list[Path]]:
    binary = voro_binary()
    version = subprocess.run(
        [str(binary), "--version"], capture_output=True, text=True, check=True
    ).stdout.strip()
    materials = []
    inputs = []
    for slug, path in source_files():
        materials.append(material(binary, slug, path))
        inputs.append(path)
    document = {"materials": materials, "radii": "pymatgen atomic radii, 1.0 A fallback"}
    return document, inputs, version


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs, version = build()
    document = common.envelope(
        generator="scripts/reference/local/voronoi.py",
        command="VORO_BIN=/path/to/voro++ python scripts/reference/local/voronoi.py",
        inputs=inputs,
        tool_versions={**common.versions("pymatgen", "numpy"), "voro++": version},
        tolerances=TOLERANCES,
        cases=[cases],
    )
    return common.finish("local", "voronoi", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
