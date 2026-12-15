"""Recorded external-engine runs and GFN comparisons (Task 24.7.8).

The raw files under ``crates/xtalforge-ff/tests/fixtures/engines/external``
were produced by real DFTB+ 25.1 (mio-1-1) and xTB 6.8.0 runs on inputs
written by the xtalforge API. This script parses those recorded outputs (with
ASE 3.29.0 for the DFTB+ ``results.tag``/``detailed.out`` pair and independent
arithmetic for the xTB files) and writes the committed reference fixture.
"""

from __future__ import annotations

import argparse
import math
import re
import shutil
import sys
import tempfile
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

EXTERNAL = "crates/xtalforge-ff/tests/fixtures/engines/external"
RUNS = f"{EXTERNAL}/engine_runs"
GFN = f"{EXTERNAL}/gfn_xtb"

# Match the boundary constants in xtalforge-ff::external.
HARTREE_TO_EV = 27.211386245988
BOHR_TO_ANGSTROM = 0.529177210903
HARTREE_PER_BOHR_TO_EV_PER_ANGSTROM = HARTREE_TO_EV / BOHR_TO_ANGSTROM
TOLERANCES = {"engine_relative": 1e-12, "ase_relative": 1e-7, "gfn_eh": 1e-6}

STRUCTURES = {
    "methane": "tests/materials/molecules/methane.xyz",
    "water": "tests/materials/molecules/water.xyz",
    "benzene": "tests/materials/molecules/benzene.xyz",
    "bdc": "tests/materials/molecules/bdc.xyz",
    "si8": "tests/corpus/simple/Si.cif",
}
DFTB_CASES = ["methane", "water", "benzene", "bdc"]
XTB_CASES = ["methane", "water", "benzene", "bdc", "si8"]
GFN_EXISTING = [
    "water",
    "ammonia",
    "methane",
    "benzene",
    "ethane",
    "allene",
    "h2o2",
    "cyclohexane",
]
GFN_EXTRA = [
    "methanol",
    "ethanol",
    "formaldehyde",
    "acetaldehyde",
    "pyridine",
    "pyrrole",
    "methylamine",
    "dimethyl_ether",
    "acetone",
    "ethyne",
    "acetonitrile",
    "propene",
]
GFN_CASES = GFN_EXISTING + GFN_EXTRA


def text_at(path: str) -> str:
    return (common.ROOT / path).read_text()


def dftb_raw(path: str) -> tuple[float, list[list[float]]]:
    lines = text_at(path).splitlines()
    energy = None
    for line in lines:
        if "Total energy:" in line:
            energy = float(line.split()[2])
            break
    if energy is None:
        raise SystemExit(f"missing Total energy in {path}")
    forces: list[list[float]] = []
    for index, line in enumerate(lines):
        if "Total Forces" in line:
            for row in lines[index + 1 :]:
                fields = row.split()
                if not fields:
                    break
                forces.append([float(fields[1]), float(fields[2]), float(fields[3])])
            break
    return energy, forces


def dftb_ase(name: str, directory: Path) -> tuple[float, list[list[float]]]:
    from ase.calculators.dftb import Dftb
    from ase.io import read

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        atoms = read(str(common.ROOT / STRUCTURES[name]))
        with tempfile.TemporaryDirectory() as scratch:
            work = Path(scratch)
            shutil.copy(directory / f"{name}.dftb.detailed.out", work / "detailed.out")
            shutil.copy(directory / f"{name}.dftb.results.tag", work / "results.tag")
            calculator = Dftb(directory=str(work), label="dftb", atoms=atoms)
            calculator.atoms_input = atoms
            calculator.do_forces = True
            calculator.read_results()
    energy = float(calculator.results["energy"])
    forces = [[float(value) for value in row] for row in calculator.results["forces"]]
    if len(forces) != len(atoms):
        raise SystemExit(f"ASE force count mismatch for {name}")
    return energy, forces


def xtb_raw(stdout_path: str, gradient_path: str) -> tuple[float, list[list[float]]]:
    energy_match = re.findall(
        r"TOTAL ENERGY\s+([-+]?[0-9]*\.?[0-9]+(?:[Ee][-+]?[0-9]+)?)\s+Eh",
        text_at(stdout_path),
    )
    if not energy_match:
        raise SystemExit(f"missing TOTAL ENERGY in {stdout_path}")
    energy = float(energy_match[-1])
    gradients: list[list[float]] = []
    coordinates = 0
    in_gradient = False
    for line in text_at(gradient_path).splitlines():
        stripped = line.strip()
        if stripped == "$grad":
            in_gradient = True
            continue
        if not in_gradient:
            continue
        if stripped == "$end":
            break
        fields = stripped.split()
        if len(fields) == 4 and re.fullmatch(r"[A-Za-z][A-Za-z0-9]*", fields[3]):
            coordinates += 1
            continue
        if len(fields) != 3:
            continue
        try:
            values = [float(field) for field in fields]
        except ValueError:
            continue
        if not all(math.isfinite(value) for value in values):
            raise SystemExit(f"non-finite gradient in {gradient_path}")
        gradients.append([-value * HARTREE_PER_BOHR_TO_EV_PER_ANGSTROM for value in values])
    if not gradients or len(gradients) != coordinates:
        raise SystemExit(
            f"{gradient_path}: {len(gradients)} gradients for {coordinates} coordinate rows"
        )
    return energy, gradients


def xtb_energy_file(path: str) -> float:
    lines = text_at(path).splitlines()
    in_energy = False
    values: list[float] = []
    for line in lines:
        stripped = line.strip()
        if stripped == "$energy":
            in_energy = True
            continue
        if not in_energy:
            continue
        if stripped == "$end":
            break
        fields = stripped.split()
        if len(fields) >= 2 and fields[0].isdigit():
            values.append(float(fields[1]))
    if not values:
        raise SystemExit(f"missing energy in {path}")
    return values[-1]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    inputs: list[str] = sorted(set(STRUCTURES.values()))
    cases: list[dict] = []
    for name in DFTB_CASES:
        raw = f"{RUNS}/{name}.dftb.detailed.out"
        results_tag = f"{RUNS}/{name}.dftb.results.tag"
        hsd = f"{RUNS}/{name}.dftb.hsd"
        gen = f"{RUNS}/{name}.dftb.gen"
        inputs.extend([hsd, gen, raw, results_tag])
        energy_h, forces_hb = dftb_raw(raw)
        ase_energy, ase_forces = dftb_ase(name, common.ROOT / RUNS)
        cases.append(
            {
                "kind": "dftb_run",
                "name": name,
                "engine": "DFTB+ 25.1 (mio-1-1)",
                "structure": STRUCTURES[name],
                "input_hsd": hsd,
                "input_gen": gen,
                "detailed_out": raw,
                "results_tag": results_tag,
                "engine_energy_hartree": energy_h,
                "engine_forces_hartree_per_bohr": forces_hb,
                "energy_eV": energy_h * HARTREE_TO_EV,
                "forces_eV_per_A": [
                    [value * HARTREE_PER_BOHR_TO_EV_PER_ANGSTROM for value in row]
                    for row in forces_hb
                ],
                "ase_energy_eV": ase_energy,
                "ase_forces_eV_per_A": ase_forces,
            }
        )
    for name in XTB_CASES:
        coord = f"{RUNS}/{name}.xtb.coord.xyz"
        stdout = f"{RUNS}/{name}.xtb.out"
        gradient = f"{RUNS}/{name}.xtb.gradient"
        inputs.extend([coord, stdout, gradient])
        energy_h, forces = xtb_raw(stdout, gradient)
        cases.append(
            {
                "kind": "xtb_run",
                "name": name,
                "engine": "xTB 6.8.0 (GFN2-xTB)",
                "structure": STRUCTURES[name],
                "input_coord": coord,
                "stdout": stdout,
                "gradient": gradient,
                "engine_energy_hartree": energy_h,
                "energy_eV": energy_h * HARTREE_TO_EV,
                "forces_eV_per_A": forces,
            }
        )
    for name in GFN_CASES:
        xyz = f"{GFN}/{name}.xyz"
        energies = {f"gfn{method}_eh": xtb_energy_file(f"{GFN}/{name}.gfn{method}.energy")
                    for method in (0, 1, 2)}
        inputs.append(xyz)
        inputs.extend(f"{GFN}/{name}.gfn{method}.energy" for method in (0, 1, 2))
        cases.append(
            {
                "kind": "gfn",
                "name": name,
                "engine": "xTB 6.8.0 (GFN0, GFN1, GFN2)",
                "structure": xyz,
                **energies,
            }
        )
    inputs = sorted(set(inputs))
    versions = common.versions("ase", "numpy", "pymatgen", "xtalforge")
    versions.update({"dftb+": "25.1 (mio-1-1)", "xtb": "6.8.0"})
    document = common.envelope(
        generator="scripts/reference/materials/external_engines.py",
        command="python scripts/reference/materials/external_engines.py",
        inputs=inputs,
        tool_versions=versions,
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "external_engines", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
