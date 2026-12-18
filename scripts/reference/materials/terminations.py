"""Slab terminations from pymatgen SlabGenerator (Tasks 24.6.8 and 24.6.9)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CASES = [
    ("si.cif", (1, 0, 0)),
    ("si.cif", (1, 1, 0)),
    ("si.cif", (1, 1, 1)),
    ("nacl.cif", (1, 0, 0)),
    ("nacl.cif", (1, 1, 0)),
    ("nacl.cif", (1, 1, 1)),
    ("rutile.cif", (1, 0, 0)),
    ("rutile.cif", (0, 0, 1)),
    ("rutile.cif", (1, 1, 0)),
    ("zno.cif", (1, 0, 0)),
    ("zno.cif", (0, 0, 1)),
    ("zno.cif", (1, 1, 0)),
    ("quartz.cif", (0, 0, 1)),
    ("quartz.cif", (1, 0, 0)),
]
TOLERANCES = {"terminations_exact": 0.5, "terminations_shift_fraction": 1e-3}


def case_for(name: str, hkl: tuple[int, int, int]) -> dict:
    from pymatgen.core import Structure
    from pymatgen.core.surface import SlabGenerator

    path = common.ROOT / "tests" / "materials" / name
    structure = Structure.from_file(str(path))
    generator = SlabGenerator(
        structure,
        hkl,
        8.0,
        10.0,
        lll_reduce=False,
        center_slab=True,
        primitive=False,
    )
    slabs = generator.get_slabs(filter_out_sym_slabs=False)
    terminations = []
    for slab in slabs:
        top = max(float(value) for value in slab.frac_coords[:, 2])
        normal_height = float(slab.lattice.c)
        elements = sorted(
            {
                site.species.elements[0].symbol
                for site in slab
                if (top - float(site.frac_coords[2])) * normal_height < 0.1
            }
        )
        terminations.append(elements)
    terminations.sort()
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "hkl": list(hkl),
        "n_terminations": len(terminations),
        "shifts": sorted(float(slab.shift) for slab in slabs),
        "terminations": terminations,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(name, hkl) for name, hkl in CASES]
    inputs = sorted({common.ROOT / "tests" / "materials" / name for name, _ in CASES})
    document = common.envelope(
        generator="scripts/reference/materials/terminations.py",
        command="python scripts/reference/materials/terminations.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "terminations", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
