"""Guest parameters, UFF host mixing and RASPA energy grids (Task 24.9.5).

The parameter tables are transcribed from the cited force-field papers. The
RASPA grid is produced by RASPA 2.0.50's ``MakeASCIGrid`` on a single carbon
atom in a 32 A cubic cell with TraPPE CH4, spacing 3.2 A and a 15 A cutoff;
the 10x10x10 interior points are stored in eV (RASPA writes K). Set RASPA_BIN
(or have ``simulate`` on PATH) and RASPA_DIR to the RASPA data directory.
"""

from __future__ import annotations

import argparse
import math
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

KB_EV = 8.617333262e-5
KCAL_PER_MOL_TO_EV = 0.0433641
UFF_SOURCE = {
    # element: (x1 / A, d1 / (kcal/mol)), Rappe et al. 1992 Table 1.
    "C": (3.851, 0.105),
    "H": (2.886, 0.044),
    "O": (3.500, 0.060),
    "Zn": (2.763, 0.124),
    "Si": (4.295, 0.402),
}
GUEST_PARAMETERS = [
    {
        "name": "CO2",
        "source": "Potoff and Siepmann, AIChE J. 47 (2001) 1676, TraPPE",
        "atoms": [
            {"element": "C", "position": [0.0, 0.0, 0.0], "sigma": 2.80, "epsilon_k": 27.0, "charge": 0.70},
            {"element": "O", "position": [1.16, 0.0, 0.0], "sigma": 3.05, "epsilon_k": 79.0, "charge": -0.35},
            {"element": "O", "position": [-1.16, 0.0, 0.0], "sigma": 3.05, "epsilon_k": 79.0, "charge": -0.35},
        ],
    },
    {
        "name": "N2",
        "source": "Potoff and Siepmann, AIChE J. 47 (2001) 1676, TraPPE",
        "atoms": [
            {"element": "N", "position": [0.55, 0.0, 0.0], "sigma": 3.31, "epsilon_k": 36.0, "charge": -0.482},
            {"element": "X", "position": [0.0, 0.0, 0.0], "sigma": 0.0, "epsilon_k": 0.0, "charge": 0.964},
            {"element": "N", "position": [-0.55, 0.0, 0.0], "sigma": 3.31, "epsilon_k": 36.0, "charge": -0.482},
        ],
    },
    {
        "name": "CH4",
        "source": "Martin and Siepmann, J. Phys. Chem. B 102 (1998) 2569, TraPPE-UA",
        "atoms": [
            {"element": "C", "position": [0.0, 0.0, 0.0], "sigma": 3.73, "epsilon_k": 148.0, "charge": 0.0},
        ],
    },
    {
        "name": "H2",
        "source": "Sun et al., Sci. Adv. 7 (2021) eabg3983, TraPPE H2",
        "atoms": [
            {"element": "H", "position": [0.3705, 0.0, 0.0], "sigma": 3.03, "epsilon_k": 8.06, "charge": 0.47},
            {"element": "X", "position": [0.0, 0.0, 0.0], "sigma": 0.0, "epsilon_k": 0.0, "charge": -0.94},
            {"element": "H", "position": [-0.3705, 0.0, 0.0], "sigma": 3.03, "epsilon_k": 8.06, "charge": 0.47},
        ],
    },
    {
        "name": "H2O",
        "source": "Berendsen et al., J. Phys. Chem. 91 (1987) 6269, SPC/E",
        "atoms": [
            {"element": "O", "position": [0.0, 0.0, 0.0], "sigma": 3.166, "epsilon_k": 78.2, "charge": -0.8476},
            {"element": "H", "position": [1.0, 0.0, 0.0], "sigma": 0.0, "epsilon_k": 0.0, "charge": 0.4238},
            {
                "element": "H",
                "position": [-0.33331324756823727, 0.9428161427317179, 0.0],
                "sigma": 0.0,
                "epsilon_k": 0.0,
                "charge": 0.4238,
            },
        ],
    },
]
CELL = 32.0
SPACING = 3.2
CUTOFF = 15.0
C_FRACTION = [0.05, 0.0, 0.0]
HOST_SIGMA = UFF_SOURCE["C"][0]
HOST_EPSILON_K = UFF_SOURCE["C"][1] * KCAL_PER_MOL_TO_EV / KB_EV
GUEST_SIGMA = 3.73
GUEST_EPSILON_K = 148.0
SHAPE = [10, 10, 10]


def binary() -> Path:
    candidate = os.environ.get("RASPA_BIN") or shutil.which("simulate")
    if not candidate:
        raise SystemExit("RASPA_BIN is not set and `simulate` is not in PATH")
    return Path(candidate)


def raspa_data() -> Path:
    candidate = os.environ.get("RASPA_DIR")
    if candidate:
        return Path(candidate)
    return binary().resolve().parent.parent / "share" / "raspa"


def input_files() -> dict[str, str]:
    cross_epsilon = math.sqrt(HOST_EPSILON_K * GUEST_EPSILON_K)
    cross_sigma = 0.5 * (HOST_SIGMA + GUEST_SIGMA)
    simulation = "\n".join(
        [
            "SimulationType                MakeASCIGrid",
            "Forcefield                    Local",
            "Framework 0",
            "FrameworkName                 framework",
            "RemoveAtomNumberCodeFromLabel no",
            "UnitCells                     1 1 1",
            f"CutOff                        {CUTOFF}",
            "NumberOfGrids                 1",
            "GridTypes                     C_CH41",
            f"SpacingVDWGrid                {SPACING}",
            f"SpacingCoulombGrid            {SPACING}",
            "",
        ]
    )
    cif = "\n".join(
        [
            "data_framework",
            f"_cell_length_a {CELL:.8f}",
            f"_cell_length_b {CELL:.8f}",
            f"_cell_length_c {CELL:.8f}",
            "_cell_angle_alpha 90.00000000",
            "_cell_angle_beta 90.00000000",
            "_cell_angle_gamma 90.00000000",
            "_symmetry_space_group_name_H-M 'P 1'",
            "_symmetry_Int_Tables_number 1",
            "loop_",
            "_atom_site_label",
            "_atom_site_type_symbol",
            "_atom_site_fract_x",
            "_atom_site_fract_y",
            "_atom_site_fract_z",
            "_atom_site_charge",
            "_atom_site_occupancy",
            f"C_1 C_1 {C_FRACTION[0]:.8f} {C_FRACTION[1]:.8f} {C_FRACTION[2]:.8f} 0.0 1.0",
            "",
        ]
    )
    molecule = "\n".join(
        [
            "# critical constants: Temperature [T], Pressure [Pa], and Acentric factor [-]",
            "190.564",
            "4599200.0",
            "0.01142",
            "# Number Of Atoms",
            "1",
            "# Number of groups",
            "1",
            "# CH4-group",
            "rigid",
            "# number of atoms",
            "1",
            "# atomic positions",
            "0 C_CH41 0.0 0.0 0.0",
            "# Chiral centers Bond  BondDipoles Bend  UrayBradley InvBend  Torsion Imp. Torsion Bond/Bond Stretch/Bend Bend/Bend Stretch/Torsion Bend/Torsion IntraVDW IntraCoulomb",
            "               0    0            0    0            0       0        0            0         0            0         0               0            0        0            0",
            "# Bond stretch: atom n1-n2, type, parameters",
            "# Number of config moves",
            "0",
            "",
        ]
    )
    pseudo = "\n".join(
        [
            "#number of pseudo atoms",
            "2",
            "#type print as chem oxidation mass charge polarization B-factor radii connectivity anisotropic anisotropic-type tinker-type",
            "C_1 yes C C 0 12.0110 0.0 0.0 1.0 1.9255 0 0 absolute 0",
            "C_CH41 yes C C 0 16.0430 0.0 0.0 1.0 1.865 0 0 relative 0",
            "",
        ]
    )
    mixing = "\n".join(
        [
            "# general rule for shifted vs truncated",
            "truncated",
            "# general rule tailcorrections",
            "no",
            "# number of defined interactions",
            "2",
            "# type interaction, parameters",
            f"C_1 lennard-jones {HOST_EPSILON_K:.10f} {HOST_SIGMA:.10f}",
            f"C_CH41 lennard-jones {GUEST_EPSILON_K:.10f} {GUEST_SIGMA:.10f}",
            "# general mixing rule for Lennard-Jones",
            "Lorentz-Berthelot",
            "",
        ]
    )
    force_field = "\n".join(
        [
            "# rules to overwrite",
            "0",
            "# number of defined interactions",
            "1",
            "# type type2 interaction epsilon sigma",
            f"C_1 C_CH41 lennard-jones {cross_epsilon:.10f} {cross_sigma:.10f}",
            "# mixing rules to overwrite",
            "0",
            "",
        ]
    )
    return {
        "simulation.input": simulation,
        "framework.cif": cif,
        "structures/framework.cif": cif,
        "molecules/CH4.def": molecule,
        "CH4.def": molecule,
        "pseudo_atoms.def": pseudo,
        "forcefield/local/pseudo_atoms.def": pseudo,
        "forcefield/local/force_field_mixing_rules.def": mixing,
        "force_field_mixing_rules.def": mixing,
        "forcefield/local/force_field.def": force_field,
        "force_field.def": force_field,
    }


def parse_grid(path: Path) -> list[float]:
    grid: dict[tuple[int, int, int], float] = {}
    for line in path.read_text().splitlines():
        fields = line.split()
        if len(fields) < 5:
            continue
        if fields[3] == "?":
            continue
        coordinates = [float(fields[index]) for index in range(3)]
        indices = [round(value / SPACING) for value in coordinates]
        if any(index < 0 or index >= size for index, size in zip(indices, SHAPE)):
            continue
        grid[(indices[0], indices[1], indices[2])] = float(fields[3])
    if len(grid) != SHAPE[0] * SHAPE[1] * SHAPE[2]:
        raise SystemExit(f"unexpected RASPA grid size: {len(grid)}")
    values = []
    for z in range(SHAPE[2]):
        for y in range(SHAPE[1]):
            for x in range(SHAPE[0]):
                values.append(grid[(x, y, z)] * KB_EV)
    return values


def run_raspa() -> list[float]:
    files = input_files()
    environment = dict(os.environ)
    environment["RASPA_DIR"] = str(raspa_data())
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        for relative, text in files.items():
            target = work / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(text)
        result = subprocess.run(
            [str(binary())],
            cwd=work,
            env=environment,
            capture_output=True,
            text=True,
            timeout=300,
        )
        output = result.stdout + result.stderr
        if result.returncode != 0:
            raise SystemExit(f"RASPA failed ({result.returncode}):\n{output[-2000:]}")
        if "warning" in output.lower() or "error" in output.lower():
            raise SystemExit(f"RASPA reported a warning or error:\n{output[-2000:]}")
        grid_file = work / "ASCI_Grids" / "asci_grid_C_CH41.grid"
        return parse_grid(grid_file)


def host_parameters() -> dict[str, dict[str, float | str]]:
    expected = {}
    for element, (x1, d1) in UFF_SOURCE.items():
        expected[element] = {
            "uff_source": "Rappe et al., J. Am. Chem. Soc. 114 (1992) 10024, Table 1",
            "x1": x1,
            "d1": d1,
            "sigma": x1,
            "epsilon_k": d1 * KCAL_PER_MOL_TO_EV / KB_EV,
        }
    return expected


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    values = run_raspa()
    document = common.envelope(
        generator="scripts/reference/materials/adsorption_energy.py",
        command="RASPA_BIN=<simulate> RASPA_DIR=<raspa-data> python scripts/reference/materials/adsorption_energy.py",
        inputs=[common.ROOT / "crates/xtalforge-mof/data/guests.json"],
        tool_versions={"raspa2": "2.0.50"},
        tolerances={"direct_relative": 1e-8, "raspa_grid_relative": 1e-5},
        cases=[
            {
                "name": "parameters",
                "guests": GUEST_PARAMETERS,
                "uff": host_parameters(),
            },
            {
                "name": "raspa_grid",
                "cell": CELL,
                "spacing": SPACING,
                "cutoff": CUTOFF,
                "element": "C",
                "frac": C_FRACTION,
                "guest": "CH4",
                "shape": SHAPE,
                "unit": "eV",
                "values": values,
            },
        ],
    )
    return common.finish("materials", "adsorption_energy", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
