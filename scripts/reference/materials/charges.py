"""Charge-model reference values (Task 24.7.9).

Runs Open Babel QEq, dftd4 periodic EEQ2019 and the EQeq authors' program on
small molecules and the committed CoRE MOF 2019 subset. The authors' program
is given a normalized label-first P1 CIF because its parser expects that
layout; its converged Ewald settings are ``ewald 3 4 10`` (real/reciprocal
image shells and eta). The C helper for the dftd4 C API is compiled in a
temporary directory with ``cc`` against ``DFTD4_PREFIX`` (or the prefix of the
``dftd4`` binary on PATH).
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

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

MOLECULES = ["water", "ammonia", "methane", "h2o2", "benzene"]
CELL = 60.0
TOLERANCES = {
    "qeq_absolute_e": 2e-5,
    "eeq_absolute_e": 1e-6,
    "eqeq_absolute_e": 1e-3,
}
CORE_DIR = common.ROOT / "tests" / "external" / "core_mof"
CORE_FILES = sorted(path.name for path in CORE_DIR.glob("*.cif"))
DFTD4_HELPER = r"""
#include <stdio.h>
#include <stdlib.h>
#include "dftd4.h"
int main(int argc, char **argv) {
    if (argc != 3) return 2;
    double conv = 1.889726124565062;
    double cell = atof(argv[1]) * conv;
    FILE *fp = fopen(argv[2], "r");
    if (!fp) return 3;
    int n = 0;
    if (fscanf(fp, "%d", &n) != 1 || n <= 0) return 4;
    int *z = calloc((size_t)n, sizeof(int));
    double *pos = calloc((size_t)n * 3, sizeof(double));
    for (int i = 0; i < n; i++) {
        double x, y, r;
        if (fscanf(fp, "%d %lf %lf %lf", &z[i], &x, &y, &r) != 4) return 5;
        pos[3*i] = x * conv; pos[3*i+1] = y * conv; pos[3*i+2] = r * conv;
    }
    fclose(fp);
    double charge = 0.0;
    double lattice[9] = {cell, 0, 0, 0, cell, 0, 0, 0, cell};
    bool periodic[3] = {true, true, true};
    dftd4_error error = dftd4_new_error();
    dftd4_structure mol = dftd4_new_structure(error, n, z, pos, &charge, lattice, periodic);
    if (dftd4_check_error(error)) return 6;
    dftd4_model model = dftd4_new_d4_model(error, mol);
    if (dftd4_check_error(error)) return 7;
    double *cn = calloc((size_t)n, sizeof(double));
    double *q = calloc((size_t)n, sizeof(double));
    double *c6 = calloc((size_t)n * n, sizeof(double));
    double *alpha = calloc((size_t)n, sizeof(double));
    dftd4_get_properties(error, mol, model, cn, q, c6, alpha);
    for (int i = 0; i < n; i++) printf("%.12g\n", q[i]);
    return 0;
}
"""


def parse_xyz(text: str) -> tuple[list[str], list[list[float]]]:
    lines = text.splitlines()
    count = int(lines[0].strip())
    symbols: list[str] = []
    positions: list[list[float]] = []
    for line in lines[2 : 2 + count]:
        fields = line.split()
        symbols.append(fields[0])
        positions.append([float(value) for value in fields[1:4]])
    return symbols, positions


def openbabel_qeq(text: str) -> list[float]:
    from openbabel import openbabel as ob

    conversion = ob.OBConversion()
    conversion.SetInFormat("xyz")
    molecule = ob.OBMol()
    if not conversion.ReadString(molecule, text):
        raise SystemExit("Open Babel could not read the molecule")
    model = ob.OBChargeModel.FindType("qeq")
    if model is None or not model.ComputeCharges(molecule):
        raise SystemExit("Open Babel QEq failed")
    return [float(atom.GetPartialCharge()) for atom in ob.OBMolAtomIter(molecule)]


def dftd4_prefix() -> Path:
    prefix = os.environ.get("DFTD4_PREFIX")
    if prefix:
        return Path(prefix)
    binary = os.environ.get("DFTD4_BIN") or shutil.which("dftd4")
    if binary:
        return Path(binary).resolve().parent.parent
    raise SystemExit("DFTD4_PREFIX or DFTD4_BIN is required for the dftd4 reference")


def dftd4_version(prefix: Path) -> str:
    binary = prefix / "bin" / "dftd4"
    if binary.is_file():
        result = subprocess.run(
            [str(binary), "--version"], capture_output=True, text=True, timeout=30
        )
        fields = result.stdout.strip().split()
        if fields:
            return fields[-1]
    return "3.6.0"


def compile_helper(work: Path, prefix: Path) -> Path:
    source = work / "dftd4_charges.c"
    binary = work / "dftd4_charges"
    source.write_text(DFTD4_HELPER)
    result = subprocess.run(
        [
            "cc",
            str(source),
            f"-I{prefix / 'include'}",
            f"-L{prefix / 'lib'}",
            "-ldftd4",
            f"-Wl,-rpath,{prefix / 'lib'}",
            "-o",
            str(binary),
        ],
        capture_output=True,
        text=True,
        timeout=120,
    )
    if result.returncode != 0:
        raise SystemExit(f"could not compile dftd4 helper:\n{result.stderr}")
    return binary


def atomic_numbers() -> dict[str, int]:
    return {"H": 1, "C": 6, "N": 7, "O": 8}


def dftd4_eeq(helper: Path, work: Path, name: str, symbols, positions) -> list[float]:
    numbers = atomic_numbers()
    input_file = work / f"{name}.txt"
    lines = [str(len(symbols))]
    for symbol, point in zip(symbols, positions):
        lines.append(
            f"{numbers[symbol]} {point[0]:.15g} {point[1]:.15g} {point[2]:.15g}"
        )
    input_file.write_text("\n".join(lines) + "\n")
    result = subprocess.run(
        [str(helper), str(CELL), str(input_file)],
        capture_output=True,
        text=True,
        timeout=120,
    )
    if result.returncode != 0:
        raise SystemExit(f"dftd4 helper failed ({result.returncode}) for {name}")
    return [float(line) for line in result.stdout.splitlines() if line.strip()]


def normalized_cif(path: Path) -> str:
    lines = path.read_text().splitlines()
    cell: dict[str, str] = {}
    for line in lines:
        stripped = line.strip()
        for key in (
            "_cell_length_a",
            "_cell_length_b",
            "_cell_length_c",
            "_cell_angle_alpha",
            "_cell_angle_beta",
            "_cell_angle_gamma",
        ):
            if stripped.startswith(key) and len(stripped.split()) >= 2:
                cell[key] = stripped.split()[1]
    headers: list[str] = []
    start = 0
    for index, line in enumerate(lines):
        if line.strip() != "loop_" or index + 1 >= len(lines):
            continue
        if not lines[index + 1].strip().startswith("_atom_site_"):
            continue
        cursor = index + 1
        current: list[str] = []
        while cursor < len(lines) and lines[cursor].strip().startswith("_atom_site_"):
            current.append(lines[cursor].strip())
            cursor += 1
        if (
            "_atom_site_type_symbol" in current
            and "_atom_site_label" in current
            and "_atom_site_fract_x" in current
        ):
            headers = current
            start = cursor
            break
    if not headers:
        raise SystemExit(f"no atom-site loop in {path}")
    index_type = headers.index("_atom_site_type_symbol")
    index_label = headers.index("_atom_site_label")
    index_x = headers.index("_atom_site_fract_x")
    index_y = headers.index("_atom_site_fract_y")
    index_z = headers.index("_atom_site_fract_z")
    rows: list[list[str]] = []
    for line in lines[start:]:
        stripped = line.strip()
        if (
            not stripped
            or stripped.startswith("#")
            or stripped.startswith("loop_")
            or stripped.startswith("_")
            or stripped.startswith("data_")
        ):
            break
        parts = stripped.split()
        if len(parts) <= max(index_type, index_label, index_x, index_y, index_z):
            break
        rows.append(parts)
    output = [
        "data_test",
        *[f"{key} {cell[key]}" for key in sorted(cell)],
        "loop_",
        "_atom_site_label",
        "_atom_site_type_symbol",
        "_atom_site_fract_x",
        "_atom_site_fract_y",
        "_atom_site_fract_z",
    ]
    for row in rows:
        output.append(
            " ".join(
                [
                    row[index_label],
                    row[index_type],
                    row[index_x],
                    row[index_y],
                    row[index_z],
                    "xxxxxxxxxxxxxxxxxxxx",
                ]
            )
        )
    return "\n".join(output) + "\n"


def eqeq_binary() -> Path:
    candidate = os.environ.get("EQEQ_BIN") or shutil.which("eqeq")
    if not candidate:
        raise SystemExit("EQEQ_BIN is required for the EQeq authors' program")
    return Path(candidate)


def authors_eqeq(work: Path, name: str, cif: Path) -> list[float]:
    binary = eqeq_binary()
    data_dir = binary.parent
    run_dir = work / name
    run_dir.mkdir(parents=True)
    for data in ("ionizationdata.dat", "chargecenters.dat"):
        shutil.copy(data_dir / data, run_dir / data)
    target = run_dir / f"{name}.cif"
    target.write_text(normalized_cif(cif))
    result = subprocess.run(
        [str(binary), target.name, "1.2", "-2.0", "6", "ewald", "3", "4", "10"],
        cwd=run_dir,
        capture_output=True,
        text=True,
        timeout=900,
    )
    if result.returncode != 0:
        raise SystemExit(f"EQeq authors' program failed on {name}: {result.stderr[-500:]}")
    output = run_dir / f"{name}.cif_EQeq_ewald_1.20_-2.00.json"
    return [float(value) for value in json.loads(output.read_text())]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    prefix = dftd4_prefix()
    molecule_inputs = [
        common.ROOT / "tests" / "materials" / "molecules" / "cccbdb" / f"{name}.xyz"
        for name in MOLECULES
    ]
    core_inputs = [CORE_DIR / name for name in CORE_FILES]
    qeq_cases = []
    eeq_cases = []
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        helper = compile_helper(work, prefix)
        for name, path in zip(MOLECULES, molecule_inputs):
            text = path.read_text()
            symbols, positions = parse_xyz(text)
            raw = openbabel_qeq(text)
            qeq_cases.append(
                {
                    "name": name,
                    "file": path.relative_to(common.ROOT).as_posix(),
                    "openbabel_sign": "charge transfer (negated to partial-charge sign)",
                    "charges": [-value for value in raw],
                }
            )
            eeq_cases.append(
                {
                    "name": name,
                    "file": path.relative_to(common.ROOT).as_posix(),
                    "cell": CELL,
                    "charges": dftd4_eeq(helper, work, name, symbols, positions),
                }
            )
        eqeq_cases = []
        for path in core_inputs:
            name = path.stem
            eqeq_cases.append(
                {
                    "file": path.relative_to(common.ROOT).as_posix(),
                    "charges": authors_eqeq(work, name, path),
                }
            )
    try:
        import importlib.metadata

        openbabel_version = importlib.metadata.version("openbabel-wheel")
    except Exception:
        openbabel_version = "3.1.1"
    document = common.envelope(
        generator="scripts/reference/materials/charges.py",
        command=(
            "DFTD4_PREFIX=<prefix> EQEQ_BIN=<eqeq> python "
            "scripts/reference/materials/charges.py"
        ),
        inputs=molecule_inputs + core_inputs,
        tool_versions={
            "openbabel": openbabel_version,
            "dftd4": dftd4_version(prefix),
            "eqeq": "64bcfdd9c23f",
        },
        tolerances=TOLERANCES,
        cases=[
            {
                "name": "openbabel_qeq",
                "note": "Open Babel 3.1.1 reports the opposite sign (charge transfer); values are negated to partial-charge sign",
                "molecules": qeq_cases,
            },
            {"name": "dftd4_eeq", "molecules": eeq_cases},
            {
                "name": "eqeq_authors_core",
                "method": "ewald 3 4 10, dielectric 1.2, H affinity -2.0, six decimals",
                "files": eqeq_cases,
            },
        ],
    )
    return common.finish("materials", "charges", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
