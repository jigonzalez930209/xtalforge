"""Slab geometry from ASE and pymatgen (Task 24.2.6).

ASE `surface` supplies the conventional in-plane cell, atom count, requested
vacuum and positions. pymatgen `SlabGenerator(primitive=False)` supplies the
surface normal and the in-plane area; its `min_vacuum_size` is a minimum and
its broken-bond count needs a user bond dictionary, so those two quantities
are recorded as documented deviations rather than asserted against it.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MATERIALS = ["cu", "fe", "mg", "rutile", "srtio3", "quartz", "mos2"]
HKLS = [(1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 1, 0), (2, 1, 1)]
LAYERS = 1
VACUUM = 10.0
TOLERANCES = {
    "area_relative": 1e-6,
    "normal_relative": 1e-6,
    "position_A": 1e-6,
}


def area(cell) -> float:
    import numpy as np

    a = np.array(cell[0], dtype=float)
    b = np.array(cell[1], dtype=float)
    return float(np.linalg.norm(np.cross(a, b)))


def build() -> tuple[list[dict], list[Path]]:
    import ase.io
    import numpy as np
    from ase.build import surface
    from pymatgen.core import Structure
    from pymatgen.core.surface import SlabGenerator

    cases = []
    inputs = []
    for name in MATERIALS:
        path = common.ROOT / "tests" / "materials" / f"{name}.cif"
        atoms = ase.io.read(str(path))
        structure = Structure.from_file(str(path))
        inputs.append(path)
        for hkl in HKLS:
            slab = surface(atoms, hkl, LAYERS, vacuum=VACUUM)
            ase_cell = [[float(value) for value in row] for row in np.array(slab.cell)]
            ase_frac = slab.get_scaled_positions(wrap=True)
            ase_atoms = [
                {"element": symbol, "frac": [float(value) for value in frac]}
                for symbol, frac in zip(slab.get_chemical_symbols(), ase_frac)
            ]
            try:
                generated = SlabGenerator(
                    structure,
                    hkl,
                    min_slab_size=1,
                    min_vacuum_size=VACUUM,
                    center_slab=False,
                    primitive=False,
                ).get_slab()
                pg_cell = [
                    [float(value) for value in row] for row in generated.lattice.matrix
                ]
                pymatgen = {
                    "cell": pg_cell,
                    "normal": [float(value) for value in generated.normal],
                    "area": area(pg_cell),
                    "n_atoms": len(generated),
                }
            except Exception as error:  # noqa: BLE001 - recorded per face
                print(f"skip {name} {hkl} pymatgen: {error}", file=sys.stderr)
                pymatgen = None
            cases.append(
                {
                    "file": path.relative_to(common.ROOT).as_posix(),
                    "hkl": list(hkl),
                    "layers": LAYERS,
                    "vacuum": VACUUM,
                    "ase": {
                        "cell": ase_cell,
                        "area": area(ase_cell),
                        "n_atoms": len(ase_atoms),
                        "atoms": ase_atoms,
                    },
                    "pymatgen": pymatgen,
                }
            )
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/core/slabs.py",
        command="python scripts/reference/core/slabs.py",
        inputs=inputs,
        tool_versions=common.versions("ase", "pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "slabs", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
