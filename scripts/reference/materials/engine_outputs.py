"""Recorded VASP outputs parsed by pymatgen and ASE (Task 24.12.2)."""

from __future__ import annotations

import argparse
import gzip
import math
import sys
import warnings
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

EXTERNAL = "crates/xtalforge-engines/tests/fixtures/engines/external"
TOLERANCES = {"relative": 1e-12, "mass_relative": 1e-12}
MASS_FACTOR = 7.619_964_222_971_922


def read_text(path: str) -> str:
    full = common.ROOT / path
    if path.endswith(".gz"):
        with gzip.open(full, "rt") as handle:
            return handle.read()
    return full.read_text()


def outcar_case(name: str, path: str):
    from ase.io import read
    from ase.units import GPa
    from pymatgen.io.vasp.outputs import Outcar

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        outcar = Outcar(str(common.ROOT / path))
        atoms = read(str(common.ROOT / path))
    energy = float(outcar.final_energy)
    ase_energy = float(atoms.get_potential_energy())
    assert math.isclose(energy, ase_energy, rel_tol=1e-9, abs_tol=1e-9), (
        name,
        energy,
        ase_energy,
    )
    forces = np.asarray(atoms.get_forces(), dtype=float).tolist()
    stress_ase = np.asarray(atoms.get_stress(voigt=False), dtype=float)
    stress_gpa = (-stress_ase / GPa).tolist()
    magnetic = []
    if outcar.magnetization:
        magnetic = [float(item["tot"]) for item in outcar.magnetization]
    try:
        ase_magnetic = [float(value) for value in atoms.get_magnetic_moments()]
    except Exception:  # noqa: BLE001 - ASE exposes the property only when present
        ase_magnetic = []
    if magnetic:
        assert len(magnetic) == len(ase_magnetic)
        assert all(
            math.isclose(left, right, rel_tol=1e-6, abs_tol=1e-6)
            for left, right in zip(magnetic, ase_magnetic)
        )
    return {
        "kind": "outcar",
        "name": name,
        "file": path,
        "energy_eV": energy,
        "forces_eV_per_A": forces,
        "stress_gpa": stress_gpa,
        "fermi_eV": float(outcar.efermi),
        "magnetic_moments": magnetic,
    }


def fit_mass(distances, energies, edge_index, window):
    start = max(0, edge_index - window)
    end = min(len(distances), edge_index + window + 1)
    x = distances[start:end] - distances[edge_index]
    y = energies[start:end]
    design = np.column_stack([np.ones_like(x), x, x * x])
    coefficients, *_ = np.linalg.lstsq(design, y, rcond=None)
    curvature = 2.0 * float(coefficients[2])
    return {
        "mass": MASS_FACTOR / curvature,
        "curvature": curvature,
        "k": float(distances[edge_index]),
        "energy": float(energies[edge_index]),
        "points": int(end - start),
    }


def vasprun_case(name: str, path: str, with_bands: bool):
    from pymatgen.io.vasp.outputs import Vasprun

    text = read_text(path)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        # Vasprun accepts a filename; write the decompressed text to a temp
        # file next to the reference workspace.
        scratch = common.ROOT / "target" / "validation" / f"{name}.xml"
        scratch.parent.mkdir(parents=True, exist_ok=True)
        scratch.write_text(text)
        try:
            run = Vasprun(
                str(scratch), parse_projected_eigen=False, parse_potcar_file=False
            )
        finally:
            scratch.unlink(missing_ok=True)
    last = run.ionic_steps[-1]
    forces = np.asarray(last.get("forces", []), dtype=float).tolist()
    stress = (np.asarray(last.get("stress", np.zeros((3, 3))), dtype=float) * 0.1).tolist()
    record = {
        "kind": "vasprun",
        "name": name,
        "file": path,
        "energy_eV": float(run.final_energy),
        "forces_eV_per_A": forces,
        "stress_gpa": stress,
        "fermi_eV": float(run.efermi) if run.efermi is not None else None,
        "magnetic_moments": [],
    }
    dos = run.complete_dos
    spin_up = next(iter(dos.densities))
    energies = np.asarray(dos.energies, dtype=float)
    density_up = np.asarray(dos.densities[spin_up], dtype=float)
    channels = {"spin_up": density_up.tolist()}
    total = density_up
    integrated = np.asarray(run.idos.densities[spin_up], dtype=float)
    if len(run.idos.densities) > 1:
        other = [spin for spin in dos.densities if spin != spin_up][0]
        density_down = np.asarray(dos.densities[other], dtype=float)
        channels["spin_down"] = density_down.tolist()
        total = density_up + density_down
        integrated = integrated + np.asarray(run.idos.densities[other], dtype=float)
    record["dos"] = {
        "energies": energies.tolist(),
        "total": total.tolist(),
        "integrated": integrated.tolist(),
        "channels": channels,
        "fermi_eV": float(dos.efermi) if dos.efermi is not None else None,
    }
    if with_bands:
        band_structure = run.get_band_structure(
            kpoints_filename=None, line_mode=False
        )
        spin = next(iter(band_structure.bands))
        eigenvalues = np.asarray(run.eigenvalues[spin], dtype=float)
        if eigenvalues.ndim == 3 and eigenvalues.shape[-1] == 2:
            energies_k = eigenvalues[:, :, 0].tolist()
            occupations_k = eigenvalues[:, :, 1].tolist()
        else:
            energies_k = eigenvalues.tolist()
            occupations_k = []
        kpoints = np.asarray(run.actual_kpoints, dtype=float)
        weights = np.asarray(run.actual_kpoints_weights, dtype=float)
        reciprocal = np.asarray(
            run.final_structure.lattice.reciprocal_lattice.matrix, dtype=float
        )
        cart = kpoints @ reciprocal
        distances = np.zeros(len(cart), dtype=float)
        for index in range(1, len(cart)):
            distances[index] = distances[index - 1] + np.linalg.norm(
                cart[index] - cart[index - 1]
            )
        gap = band_structure.get_band_gap()
        direct = float(band_structure.get_direct_band_gap())
        vbm = band_structure.get_vbm()
        cbm = band_structure.get_cbm()
        vbm_kpoint = int(vbm["kpoint_index"][0])
        cbm_kpoint = int(cbm["kpoint_index"][0])
        band_energies = np.asarray(band_structure.bands[spin], dtype=float).T
        vbm_band = int(np.argmin(np.abs(band_energies[vbm_kpoint] - vbm["energy"])))
        cbm_band = int(np.argmin(np.abs(band_energies[cbm_kpoint] - cbm["energy"])))
        window = 3
        record["bands"] = {
            "kpoints": kpoints.tolist(),
            "weights": weights.tolist(),
            "energies": energies_k,
            "occupations": occupations_k,
            "fermi_eV": float(run.efermi) if run.efermi is not None else None,
            "gap": {
                "energy": float(gap["energy"]),
                "direct": bool(gap["direct"]),
                "direct_energy": direct,
                "vbm": float(vbm["energy"]),
                "cbm": float(cbm["energy"]),
                "vbm_kpoint": vbm_kpoint,
                "cbm_kpoint": cbm_kpoint,
            },
            "effective_masses": {
                "window": window,
                "electron": fit_mass(
                    distances, band_energies[:, cbm_band], cbm_kpoint, window
                ),
                "hole": fit_mass(
                    distances, band_energies[:, vbm_band], vbm_kpoint, window
                ),
            },
        }
    return record


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [
        outcar_case("ase-OUTCAR_example_1", f"{EXTERNAL}/ase-OUTCAR_example_1"),
        outcar_case(
            "pymatgen-OUTCAR-vasp.6.2.0",
            f"{EXTERNAL}/pymatgen-OUTCAR-vasp.6.2.0.gz",
        ),
        vasprun_case(
            "pymatgen-vasprun.indirect",
            f"{EXTERNAL}/pymatgen-vasprun.indirect.xml.gz",
            True,
        ),
        vasprun_case(
            "pymatgen-vasprun.static",
            f"{EXTERNAL}/pymatgen-vasprun.static.xml.gz",
            False,
        ),
    ]
    inputs = [
        f"{EXTERNAL}/ase-OUTCAR_example_1",
        f"{EXTERNAL}/pymatgen-OUTCAR-vasp.6.2.0.gz",
        f"{EXTERNAL}/pymatgen-vasprun.indirect.xml.gz",
        f"{EXTERNAL}/pymatgen-vasprun.static.xml.gz",
    ]
    document = common.envelope(
        generator="scripts/reference/materials/engine_outputs.py",
        command="python scripts/reference/materials/engine_outputs.py",
        inputs=inputs,
        tool_versions=common.versions("ase", "numpy", "pymatgen", "xtalforge"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "engine_outputs", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
