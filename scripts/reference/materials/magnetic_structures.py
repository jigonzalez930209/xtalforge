"""Explicit P1 magnetic cells for the GSAS-II magnetic powder fixture
(Task 24.10.3).

The cells are derived from the committed COD CC0 structures in
``tests/materials/``:

- MnO (a = 4.408 A, Fm-3m) and NiO (a = 4.1684 A, Fm-3m): a 2x2x2 conventional
  supercell with the magnetic ions on the face-centred sublattice.  The type-II
  antiferromagnetic order has ``k = (1/2, 1/2, 1/2)`` and spin sign
  ``(-1)**round(2 (x + y + z))`` in the supercell fractional coordinates, with
  the moments chosen along c (5 mu_B for Mn2+, 2 mu_B for Ni2+).
- alpha-Fe2O3 (a = 5.0079 A, c = 13.6467 A, R-3c): the hexagonal conventional
  cell with the 12 Fe3+ sites paired by inversion and opposite 5 mu_B moments
  along c (a k = 0 collinear antiferromagnetic model), and the 18 O2- sites
  nonmagnetic; the magnetic phase retains only the Fe moment rows.

The O rows stay in the atom loop so xtalforge sees the complete material cell;
they have no ``atom_site_moment`` rows, which is why the validation test reads
the cell with ``allow_missing_moments = true``.  GSAS-II builds its magnetic
phase from the moment rows alone.  Run with pymatgen installed or ``--check``
to verify the committed bytes.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
MATERIALS = ROOT / "tests" / "materials"
OUTPUT = ROOT / "tests" / "reference" / "materials"

CASES = (
    ("mno", "mno.cif", "Mn", 2, 5.0),
    ("nio", "nio.cif", "Ni", 2, 2.0),
)


def format_number(value: float) -> str:
    return f"{value:.10f}".rstrip("0").rstrip(".") or "0"


def write_mcif(name: str, structure, moments: list[list[float]], charges: dict[str, int]) -> str:
    lattice = structure.lattice
    lines = [
        f"data_magnetic_{name}",
        "_parent_space_group.name_H-M_alt 'P 1'",
        "_space_group.magn_name_BNS 'P 1'",
        f"_cell_length_a {format_number(lattice.a)}",
        f"_cell_length_b {format_number(lattice.b)}",
        f"_cell_length_c {format_number(lattice.c)}",
        f"_cell_angle_alpha {format_number(lattice.alpha)}",
        f"_cell_angle_beta {format_number(lattice.beta)}",
        f"_cell_angle_gamma {format_number(lattice.gamma)}",
        "loop_",
        "_atom_site_label",
        "_atom_site_type_symbol",
        "_atom_site_fract_x",
        "_atom_site_fract_y",
        "_atom_site_fract_z",
        "_atom_site_occupancy",
        "_atom_site_U_iso_or_equiv",
        "_atom_site_charge",
    ]
    labels = []
    for index, site in enumerate(structure):
        element = site.specie.symbol
        charge = charges[element]
        charge_text = f"+{charge}" if charge > 0 else str(charge)
        label = f"{element}{index + 1}"
        labels.append(label)
        frac = site.frac_coords
        lines.append(
            f"{label} {element}{charge_text} "
            f"{format_number(frac[0])} {format_number(frac[1])} {format_number(frac[2])} "
            f"1.0 0.0 {charge}"
        )
    lines += [
        "loop_",
        "_atom_site_moment.label",
        "_atom_site_moment.crystalaxis_x",
        "_atom_site_moment.crystalaxis_y",
        "_atom_site_moment.crystalaxis_z",
    ]
    for label, moment in zip(labels, moments):
        if all(component == 0.0 for component in moment):
            continue
        lines.append(
            f"{label} {format_number(moment[0])} "
            f"{format_number(moment[1])} {format_number(moment[2])}"
        )
    lines += [
        "loop_",
        "_space_group_symop_magn_operation.id",
        "_space_group_symop_magn_operation.xyz",
        "1 'x,y,z,+1'",
        "loop_",
        "_space_group_symop_magn_centering.id",
        "_space_group_symop_magn_centering.xyz",
        "1 'x,y,z,+1'",
    ]
    return "\n".join(lines) + "\n"


def rocksalt_cases() -> dict[str, str]:
    from pymatgen.core import Structure

    output = {}
    for name, filename, magnetic, charge, magnitude in CASES:
        base = Structure.from_file(str(MATERIALS / filename))
        supercell = base.copy()
        supercell.make_supercell([[2, 0, 0], [0, 2, 0], [0, 0, 2]])
        moments = []
        for site in supercell:
            if site.specie.symbol != magnetic:
                moments.append([0.0, 0.0, 0.0])
                continue
            x, y, z = site.frac_coords
            parity = int(round(2.0 * (x + y + z))) % 2
            sign = -1.0 if parity else 1.0
            moments.append([0.0, 0.0, sign * magnitude])
        output[f"magnetic_{name}.mcif"] = write_mcif(
            name, supercell, moments, {magnetic: charge, "O": -2}
        )
    return output


def hematite_case() -> str:
    from pymatgen.core import Structure

    structure = Structure.from_file(str(MATERIALS / "fe2o3.cif"))
    iron = [index for index, site in enumerate(structure) if site.specie.symbol == "Fe"]
    if len(iron) != 12:
        raise SystemExit(f"expected 12 Fe sites in hematite, found {len(iron)}")
    signs: dict[int, float] = {}
    for index in iron:
        if index in signs:
            continue
        position = structure[index].frac_coords
        target = (-position) % 1.0
        partner = None
        for other in iron:
            if other == index:
                continue
            difference = (structure[other].frac_coords - target + 0.5) % 1.0 - 0.5
            if max(abs(component) for component in difference) < 1e-5:
                partner = other
                break
        if partner is None:
            raise SystemExit(f"no inversion partner for Fe site {index}")
        signs[index] = 1.0
        signs[partner] = -1.0
    moments = [[0.0, 0.0, signs.get(index, 0.0) * 5.0] for index in range(len(structure))]
    return write_mcif("fe2o3", structure, moments, {"Fe": 3, "O": -2})


def outputs() -> dict[Path, str]:
    files = rocksalt_cases()
    files["magnetic_fe2o3.mcif"] = hematite_case()
    return {OUTPUT / name: text for name, text in files.items()}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    failed = False
    for path, text in outputs().items():
        if arguments.check:
            if not path.is_file() or path.read_text() != text:
                print(f"reference drift: {path.relative_to(ROOT)}", file=sys.stderr)
                failed = True
        else:
            path.write_text(text)
            print(f"wrote {path.relative_to(ROOT)}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
