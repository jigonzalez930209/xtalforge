"""RASPA 2.0.50 Widom insertion comparison on five CoRE frameworks (Task 24.9.2).

The generator runs the deterministic in-tree ``mof_widom`` for CH4, CO2 and
N2 on five CoRE MOF 2019 structures and the same exported force field through
RASPA's Widom mode. Both codes use direct truncated Coulomb electrostatics,
the 15 A Lennard-Jones/Coulomb cutoff, no tail corrections and the same
TraPPE/EQeq charges (the export quantises the framework charges to 1e-5 e).
The fixture stores both estimates and their block standard errors so the Rust
test can recompute the in-tree side and check the three-sigma acceptance.
"""

from __future__ import annotations

import argparse
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

KB_EV = 8.617_333_262e-5
TEMPERATURE = 298.0
PRESSURE = 1.0
CYCLES = 1000
SAMPLES = 50_000
SEED = 7
SIGMA_LIMIT = 3.0
FRAMEWORKS = [
    "AHOKAJ_clean_pacman.cif",
    "AGUWUV_clean_pacman.cif",
    "ABAVIJ_clean_pacman.cif",
    "ELOFIU_charged_pacman.cif",
    "IRISAD01_charged_pacman.cif",
]
GUESTS = ("CH4", "CO2", "N2")
FILES = [
    common.ROOT / "tests" / "external" / "core_mof" / name
    for name in FRAMEWORKS
]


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


def export_layout(files: dict) -> dict[str, str]:
    layout = {
        "simulation.input": files["simulation_input"],
        "framework.cif": files["framework_cif"],
        "structures/framework.cif": files["framework_cif"],
        "force_field.def": files["force_field"],
        "forcefield/local/force_field.def": files["force_field"],
        "force_field_mixing_rules.def": files["mixing_rules"],
        "forcefield/local/force_field_mixing_rules.def": files["mixing_rules"],
        "pseudo_atoms.def": files["pseudo_atoms"],
        "forcefield/local/pseudo_atoms.def": files["pseudo_atoms"],
    }
    for name, text in files["molecule_definitions"].items():
        layout[f"molecules/{name}"] = text
        layout[name] = text
    return layout


def widom_input(exported: str, guest: str) -> str:
    head = exported.split("Component 0")[0]
    head = re.sub(
        r"NumberOfCycles\s+\d+", f"NumberOfCycles               {CYCLES}", head, count=1
    )
    head = re.sub(
        r"NumberOfInitializationCycles\s+\d+",
        "NumberOfInitializationCycles 0",
        head,
        count=1,
    )
    head = re.sub(r"PrintEvery\s+\d+", "PrintEvery                  1000", head, count=1)
    return (
        head
        + f"Component 0 MoleculeName    {guest}\n"
        + "MoleculeDefinition Local\n"
        + "WidomProbability 1.0\n"
        + "CreateNumberOfMolecules 0\n"
    )


def number(pattern: str, text: str) -> float:
    match = re.search(pattern, text)
    if not match:
        raise SystemExit(f"RASPA output is missing pattern: {pattern}")
    value = match.group(1)
    if value.strip() in ("nan", "inf", "-inf"):
        raise SystemExit(f"RASPA output is not finite for {pattern}: {value}")
    return float(value)


def run_raspa(layout: dict[str, str], work: Path) -> dict[str, float]:
    for relative, text in layout.items():
        target = work / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(text)
    environment = dict(os.environ)
    environment["RASPA_DIR"] = str(raspa_data())
    result = subprocess.run(
        [str(binary()), "simulation.input"],
        cwd=work,
        env=environment,
        capture_output=True,
        text=True,
        timeout=1800,
    )
    if result.returncode != 0:
        raise SystemExit(
            f"RASPA failed ({result.returncode}):\n{(result.stdout + result.stderr)[-2000:]}"
        )
    outputs = list((work / "Output").rglob("*.data"))
    if len(outputs) != 1:
        raise SystemExit(f"expected one RASPA output, found {len(outputs)}")
    text = outputs[0].read_text(errors="replace")
    warnings = re.search(r"Simulation finished,\s+(\d+) warnings", text)
    if not warnings or int(warnings.group(1)) != 0:
        raise SystemExit(f"RASPA reported warnings:\n{text[-2000:]}")
    if "missing" in text.lower() and "warning" in text.lower():
        raise SystemExit("RASPA reported a missing-definition warning")
    weight = number(
        r"Average Widom Rosenbluth-weight:\s+([0-9.eE+-]+)\s+\+/-", text
    )
    weight_error = number(
        r"Average Widom Rosenbluth-weight:\s+[0-9.eE+-]+\s+\+/-\s+([0-9.eE+-]+)",
        text,
    )
    energy_k = number(
        r"Average  <U_gh>_1-<U_h>_0:\s+(-?[0-9.eE+-]+)\s+\+/-", text
    )
    energy_error_k = number(
        r"Average  <U_gh>_1-<U_h>_0:\s+-?[0-9.eE+-]+\s+\+/-\s+([0-9.eE+-]+) \[K\]",
        text,
    )
    return {
        "raspa_rosenbluth_weight": weight,
        "raspa_rosenbluth_weight_error": weight_error,
        "raspa_mean_energy_eV": energy_k * KB_EV,
        "raspa_mean_energy_error_eV": energy_error_k * KB_EV,
        "raspa_warnings": 0,
        "raspa_returncode": 0,
    }


def sigma(actual: float, actual_error: float, expected: float, expected_error: float) -> float:
    combined = math.hypot(actual_error, expected_error)
    if actual_error + expected_error == 0.0:
        return 0.0 if actual == expected else math.inf
    return abs(actual - expected) / max(combined, 1e-300)


def case_for(path: Path, guest: str) -> dict:
    import xtalforge

    text = path.read_text(encoding="utf-8")
    files = xtalforge.mof_raspa(text, guest, TEMPERATURE, PRESSURE)
    unit_cells = re.search(r"UnitCells\s+(\d+ \d+ \d+)", files["simulation_input"])
    if not unit_cells:
        raise SystemExit(f"{path}: exported input has no UnitCells")
    layout = export_layout(files)
    layout["simulation.input"] = widom_input(layout["simulation.input"], guest)
    with tempfile.TemporaryDirectory() as directory:
        raspa = run_raspa(layout, Path(directory))
    tree = xtalforge.mof_widom(text, guest, TEMPERATURE, SAMPLES, SEED)
    henry_sigma = sigma(
        tree["henry"],
        tree["henry_error"],
        raspa["raspa_rosenbluth_weight"],
        raspa["raspa_rosenbluth_weight_error"],
    )
    energy_sigma = sigma(
        tree["mean_energy"],
        tree["mean_energy_error"],
        raspa["raspa_mean_energy_eV"],
        raspa["raspa_mean_energy_error_eV"],
    )
    print(
        f"{path.name:32s} {guest:3s} H={tree['henry']:.3g} "
        f"W={raspa['raspa_rosenbluth_weight']:.3g} zH={henry_sigma:.3f} "
        f"U={tree['mean_energy']:.4f} "
        f"Ur={raspa['raspa_mean_energy_eV']:.4f} zU={energy_sigma:.3f}",
        flush=True,
    )
    if henry_sigma > SIGMA_LIMIT or energy_sigma > SIGMA_LIMIT:
        raise SystemExit(
            f"{path.name} {guest}: outside {SIGMA_LIMIT} sigma "
            f"(henry {henry_sigma:.3f}, energy {energy_sigma:.3f})"
        )
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "guest": guest,
        "temperature_K": TEMPERATURE,
        "pressure_bar": PRESSURE,
        "cycles": CYCLES,
        "samples": SAMPLES,
        "seed": SEED,
        "unit_cells": unit_cells.group(1),
        "in_tree_henry": float(tree["henry"]),
        "in_tree_henry_error": float(tree["henry_error"]),
        "in_tree_mean_energy_eV": float(tree["mean_energy"]),
        "in_tree_mean_energy_error_eV": float(tree["mean_energy_error"]),
        "in_tree_heat_of_adsorption_eV": float(tree["heat_of_adsorption"]),
        **raspa,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(path, guest) for path in FILES for guest in GUESTS]
    document = common.envelope(
        generator="scripts/reference/mof/widom.py",
        command="RASPA_BIN=<simulate> RASPA_DIR=<raspa-data> python scripts/reference/mof/widom.py",
        inputs=FILES,
        tool_versions={"raspa2": "2.0.50", "xtalforge": common.version_of("xtalforge")},
        tolerances={"henry_sigma": SIGMA_LIMIT, "energy_sigma": SIGMA_LIMIT},
        cases=cases,
    )
    return common.finish("mof", "widom", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
