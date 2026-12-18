"""RASPA 2.0.50 GCMC comparison for the exported input sets (Task 24.9.4).

Writes each ``mof_raspa`` export unmodified, runs ``simulate``, parses the
host-adsorbate energy and loading, and compares them with the in-tree GCMC
result for the same framework, guest, temperature and pressure. The fixture
stores both results and their standard errors so the Rust test can repeat
the comparison without running RASPA.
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

KB_EV = 8.617333262e-5
TEMPERATURE = 298.0
PRESSURE = 1.0
STEPS = 200_000
SEED = 7
FILES = [
    common.ROOT / "tests" / "corpus" / "prepared" / name
    for name in (
        "HKUST-1.cif",
        "MOF-5.cif",
        "ZIF-8.cif",
        "MOF-74.cif",
        "UiO-66.cif",
    )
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
        "force_field.def": files["force_field"],
        "forcefield/local/force_field.def": files["force_field"],
        "force_field_mixing_rules.def": files["mixing_rules"],
        "forcefield/local/force_field_mixing_rules.def": files["mixing_rules"],
        "pseudo_atoms.def": files["pseudo_atoms"],
        "forcefield/local/pseudo_atoms.def": files["pseudo_atoms"],
        "structures/framework.cif": files["framework_cif"],
    }
    for name, text in files["molecule_definitions"].items():
        layout[f"molecules/{name}"] = text
        layout[name] = text
    return layout


def number(pattern: str, text: str) -> float:
    match = re.search(pattern, text)
    if not match:
        raise SystemExit(f"RASPA output is missing pattern: {pattern}")
    return float(match.group(1))


def block_values(lines: list[str], title: str) -> list[float]:
    for index, line in enumerate(lines):
        if line.strip() == title:
            values = []
            for row in lines[index + 1 :]:
                match = re.match(r"\s*Block\[\s*\d+\]\s+(-?[0-9.]+)", row)
                if match:
                    values.append(float(match.group(1)))
                elif values:
                    break
            if values:
                return values
    raise SystemExit(f"RASPA output is missing block table: {title}")


def block_mean_error(values: list[float]) -> tuple[float, float]:
    mean = sum(values) / len(values)
    if len(values) < 2:
        return mean, 0.0
    variance = sum((value - mean) ** 2 for value in values) / (len(values) - 1)
    return mean, math.sqrt(variance / len(values))


def run_raspa(layout: dict[str, str], work: Path) -> dict:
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
        timeout=900,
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
    lines = text.splitlines()
    loading = number(
        r"Average loading absolute \[mol/kg framework\]\s+([0-9.eE+-]+) \+/-", text
    )
    loading_error = number(
        r"Average loading absolute \[mol/kg framework\]\s+[0-9.eE+-]+ \+/-\s+([0-9.eE+-]+)",
        text,
    )
    conversion = number(
        r"Conversion factor molecules/unit cell -> mol/kg:\s+([0-9.eE+-]+)", text
    )
    energies = block_values(lines, "Average Host-Adsorbate energy:")
    molecules = block_values(lines, "Number of molecules:")
    if len(energies) != len(molecules):
        raise SystemExit("RASPA energy and molecule block counts differ")
    ratios = [
        energy / max(count, 1e-12) * KB_EV
        for energy, count in zip(energies, molecules)
    ]
    energy, energy_error = block_mean_error(ratios)
    return {
        "raspa_loading_mol_per_kg": loading,
        "raspa_loading_error_mol_per_kg": loading_error,
        "raspa_host_adsorbate_energy_eV": energy,
        "raspa_energy_error_eV": energy_error,
        "raspa_molecules_per_unit_cell_to_mol_per_kg": conversion,
        "raspa_warnings": 0,
        "raspa_returncode": 0,
    }


def case_for(path: Path) -> dict:
    import xtalforge

    text = path.read_text(encoding="utf-8")
    files = xtalforge.mof_raspa(text, "CH4", TEMPERATURE, PRESSURE)
    layout = export_layout(files)
    with tempfile.TemporaryDirectory() as directory:
        raspa = run_raspa(layout, Path(directory))
    isotherm = xtalforge.mof_gcmc(text, "CH4", TEMPERATURE, [PRESSURE], STEPS, SEED)
    point = isotherm["points"][0]
    conversion = raspa["raspa_molecules_per_unit_cell_to_mol_per_kg"]
    tree_loading = float(point["loading_mol_per_kg"])
    tree_loading_error = float(point["loading_error"]) * conversion
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "guest": "CH4",
        "temperature_K": TEMPERATURE,
        "pressure_bar": PRESSURE,
        "steps": STEPS,
        "seed": SEED,
        "unit_cells": re.search(r"UnitCells\s+(\d+ \d+ \d+)", files["simulation_input"]).group(1),
        "in_tree_loading_mol_per_kg": tree_loading,
        "in_tree_loading_error_mol_per_kg": tree_loading_error,
        "in_tree_mean_energy_eV": float(point["mean_energy"]),
        "in_tree_mean_energy_error_eV": float(point["mean_energy_error"]),
        "in_tree_acceptance": float(point["acceptance"]),
        **raspa,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(path) for path in FILES]
    document = common.envelope(
        generator="scripts/reference/mof/raspa.py",
        command="RASPA_BIN=<simulate> RASPA_DIR=<raspa-data> python scripts/reference/mof/raspa.py",
        inputs=FILES,
        tool_versions={"raspa2": "2.0.50", "xtalforge": common.version_of("xtalforge")},
        tolerances={"combined_sigma": 3.0, "energy_sigma": 3.0},
        cases=cases,
    )
    return common.finish("mof", "raspa", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
