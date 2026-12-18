"""Marching-cubes isosurface reference from scikit-image (Task 24.9.5).

The three scalar grids are analytic distance fields sampled on regular grids;
scikit-image's marching cubes supplies the reference area and enclosed
volume. The triangle lookup table embedded by xtalforge is also digested so a
change to the table is reviewed together with this fixture.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CASES = [
    {
        "name": "sphere",
        "shape": [20, 20, 20],
        "step": 0.1,
        "origin": [0.0, 0.0, 0.0],
        "center": [1.0, 1.0, 1.0],
        "isovalue": 0.47,
    },
    {
        "name": "shifted_sphere",
        "shape": [24, 20, 22],
        "step": 0.1,
        "origin": [0.05, 0.1, 0.15],
        "center": [1.05, 0.9, 1.05],
        "isovalue": 0.41,
    },
    {
        "name": "coarse_sphere",
        "shape": [16, 16, 16],
        "step": 0.1,
        "origin": [0.0, 0.0, 0.0],
        "center": [0.75, 0.8, 0.75],
        "isovalue": 0.37,
    },
]
TOLERANCES = {"area_relative": 1e-6, "volume_relative": 1e-6}
TABLE = (
    common.ROOT
    / "crates"
    / "xtalforge-analysis"
    / "data"
    / "marching_cubes_tri.bin"
)


def geometry(vertices: np.ndarray, faces: np.ndarray) -> tuple[float, float]:
    triangles = vertices[faces].astype(np.float64)
    cross = np.cross(
        triangles[:, 1] - triangles[:, 0], triangles[:, 2] - triangles[:, 0]
    )
    area = 0.5 * np.linalg.norm(cross, axis=1).sum()
    centre = vertices.mean(axis=0)
    shifted = triangles - centre
    volume = abs(
        np.einsum(
            "ij,ij->i", shifted[:, 0], np.cross(shifted[:, 1], shifted[:, 2])
        ).sum()
        / 6.0
    )
    return float(area), float(volume)


def simulate(case: dict) -> dict:
    from skimage import measure

    shape = case["shape"]
    step = case["step"]
    origin = np.array(case["origin"], dtype=np.float64)
    centre = np.array(case["center"], dtype=np.float64)
    xs = origin[0] + np.arange(shape[0]) * step
    ys = origin[1] + np.arange(shape[1]) * step
    zs = origin[2] + np.arange(shape[2]) * step
    grid_x, grid_y, grid_z = np.meshgrid(xs, ys, zs, indexing="ij")
    field = np.sqrt(
        (grid_x - centre[0]) ** 2
        + (grid_y - centre[1]) ** 2
        + (grid_z - centre[2]) ** 2
    )
    # Grid3 stores x-fastest data; scikit-image reads volume[z, y, x].
    volume = np.ascontiguousarray(np.transpose(field, (2, 1, 0)))
    vertices, faces, _, _ = measure.marching_cubes(
        volume,
        level=case["isovalue"],
        spacing=(step, step, step),
        method="lewiner",
    )
    xyz = vertices[:, ::-1].astype(np.float64) + origin
    area, enclosed = geometry(xyz, faces)
    return {
        **case,
        "vertices": int(len(vertices)),
        "triangles": int(len(faces)),
        "area": area,
        "enclosed_volume": enclosed,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    import skimage

    cases = [simulate(case) for case in CASES]
    document = common.envelope(
        generator="scripts/reference/materials/isosurfaces.py",
        command="python scripts/reference/materials/isosurfaces.py",
        inputs=[TABLE],
        tool_versions={
            "scikit-image": skimage.__version__,
            "numpy": np.__version__,
        },
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "isosurfaces", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
