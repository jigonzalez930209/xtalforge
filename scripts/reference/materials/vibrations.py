"""Lennard-Jones vibrations and thermochemistry from ASE (Task 24.7.5)."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {"frequency_cm": 0.1, "thermo_relative": 1e-6, "entropy_relative": 1e-5}
TEMPERATURE = 298.15
PRESSURE_PA = 1.0e5


def pentagonal_bipyramid() -> list[list[float]]:
    import numpy as np

    points = [[0.0, 0.0, 1.12], [0.0, 0.0, -1.12]]
    for index in range(5):
        angle = 2.0 * np.pi * index / 5.0
        points.append([1.12 * np.cos(angle), 1.12 * np.sin(angle), 0.0])
    return points


def lj7_case() -> dict:
    import numpy as np
    from ase import Atoms
    from ase.calculators.lj import LennardJones
    from ase.optimize import BFGS
    from ase.thermochemistry import HarmonicThermo, IdealGasThermo
    from ase.vibrations import Vibrations

    atoms = Atoms("H7", positions=np.array(pentagonal_bipyramid()))
    atoms.calc = LennardJones(epsilon=1.0, sigma=1.0, rc=3.0)
    BFGS(atoms, logfile=None).run(fmax=1e-6, steps=20000)
    vibration = Vibrations(atoms, delta=0.01, name="/tmp/xtalforge-lj7")
    vibration.run()
    raw = vibration.get_frequencies()
    frequencies = sorted(
        float(complex(value).real)
        for value in raw
        if complex(value).imag == 0.0 and complex(value).real > 1e-3
    )
    # Use the physical frequencies only: ASE also returns the rigid modes as
    # near-zero energies, and HarmonicThermo would add a spurious kT each.
    energies = [frequency * 1.2398419843320026e-4 for frequency in frequencies]
    harmonic = HarmonicThermo(energies)
    ideal = IdealGasThermo(
        energies,
        geometry="nonlinear",
        atoms=atoms,
        symmetrynumber=1,
        spin=0,
    )
    return {
        "name": "lj7",
        "positions": atoms.get_positions().tolist(),
        "energy": float(atoms.get_potential_energy()),
        "frequencies": frequencies,
        "rigid_modes": 6,
        "harmonic": {
            "zpe": float(harmonic.get_ZPE_correction()),
            "internal_energy": float(harmonic.get_internal_energy(TEMPERATURE)),
            "entropy": float(harmonic.get_entropy(TEMPERATURE)),
            "helmholtz": float(harmonic.get_helmholtz_energy(TEMPERATURE)),
        },
        "ideal_gas": {
            "internal_energy": float(ideal.get_internal_energy(TEMPERATURE)),
            "enthalpy": float(ideal.get_enthalpy(TEMPERATURE)),
            "entropy": float(ideal.get_entropy(TEMPERATURE, pressure=PRESSURE_PA)),
            "gibbs": float(ideal.get_gibbs_energy(TEMPERATURE, pressure=PRESSURE_PA)),
        },
    }


def thermo_cases() -> list[dict]:
    from ase.thermochemistry import HarmonicThermo

    cases = []
    for name, frequencies, temperature in [
        ("moderate", [100.0, 500.0, 1500.0, 3000.0], 298.15),
        ("classical", [50.0, 80.0, 120.0, 200.0, 400.0, 800.0], 1000.0),
    ]:
        energies = [f * 1.2398419843320026e-4 for f in frequencies]
        harmonic = HarmonicThermo(energies)
        cases.append(
            {
                "name": name,
                "frequencies": frequencies,
                "temperature": temperature,
                "zpe": float(harmonic.get_ZPE_correction()),
                "internal_energy": float(harmonic.get_internal_energy(temperature)),
                "entropy": float(harmonic.get_entropy(temperature)),
                "helmholtz": float(harmonic.get_helmholtz_energy(temperature)),
            }
        )
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/materials/vibrations.py",
        command="python scripts/reference/materials/vibrations.py",
        inputs=[],
        tool_versions=common.versions("ase"),
        tolerances=TOLERANCES,
        cases=[lj7_case(), *thermo_cases()],
    )
    return common.finish("materials", "vibrations", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
