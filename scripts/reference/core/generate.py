"""Cell and lattice geometry reference (Task 24.2.2).

External numbers for the repository corpus from gemmi, ASE and pymatgen:
lengths in Angstrom, angles in degrees, volume in A^3 and density in g/cm^3.
The Rust test compares xtalforge against each reference independently.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = sorted((common.ROOT / "tests" / "corpus" / "simple").glob("*.cif"))
TOLERANCES = {
    "length_A": 1e-9,
    "angle_deg": 1e-9,
    "volume_relative": 1e-9,
    "density_relative": 1e-9,
}


def gemmi_cell(path: Path) -> dict:
    import gemmi

    structure = gemmi.read_small_structure(str(path))
    cell = structure.cell
    return {
        "a": cell.a,
        "b": cell.b,
        "c": cell.c,
        "alpha": cell.alpha,
        "beta": cell.beta,
        "gamma": cell.gamma,
        "volume": cell.volume,
    }


def ase_cell(path: Path) -> dict:
    import ase.io

    atoms = ase.io.read(str(path))
    a, b, c, alpha, beta, gamma = atoms.cell.cellpar()
    return {
        "a": float(a),
        "b": float(b),
        "c": float(c),
        "alpha": float(alpha),
        "beta": float(beta),
        "gamma": float(gamma),
        "volume": float(abs(atoms.get_volume())),
    }


def pymatgen_cell(path: Path) -> dict:
    from pymatgen.core import Structure

    structure = Structure.from_file(str(path))
    lattice = structure.lattice
    return {
        "a": lattice.a,
        "b": lattice.b,
        "c": lattice.c,
        "alpha": lattice.alpha,
        "beta": lattice.beta,
        "gamma": lattice.gamma,
        "volume": lattice.volume,
        "density": structure.density,
    }


def build() -> tuple[list[dict], list[Path]]:
    cases = []
    inputs = []
    for path in FILES:
        try:
            case = {
                "file": path.relative_to(common.ROOT).as_posix(),
                "gemmi": gemmi_cell(path),
                "ase": ase_cell(path),
                "pymatgen": pymatgen_cell(path),
            }
        except Exception as error:  # noqa: BLE001 - recorded per file
            print(f"skip {path.name}: {error}", file=sys.stderr)
            continue
        cases.append(case)
        inputs.append(path)
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/core/generate.py",
        command="python scripts/reference/core/generate.py",
        inputs=inputs,
        tool_versions=common.versions("gemmi", "ase", "pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("core", "cell_geometry", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
