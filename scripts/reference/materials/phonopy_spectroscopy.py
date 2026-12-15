"""Born-charge and polarizability intensities against Phonopy-Spectroscopy (Task 24.10.10)."""

from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {"relative": 1e-12}
RAMAN_SCALE = 45.0


def mass(element: str) -> float:
    import xtalforge

    return float(xtalforge.element_info(element)["mass"])


def normalize_mass(vectors, elements):
    masses = [mass(element) for element in elements]
    norm_squared = sum(m * float(np.dot(v, v)) for m, v in zip(masses, vectors))
    scale = math.sqrt(norm_squared)
    return [[round(float(value / scale), 15) for value in vector] for vector in vectors]


def ir_case(name, elements, real_modes, born_tensors):
    from spectroscopy.ir import calculate_ir_intensity

    recorded_modes = []
    for mode, frequency, raw_vectors in real_modes:
        displacement = normalize_mass(raw_vectors, elements)
        intensity = float(calculate_ir_intensity(np.asarray(displacement), np.asarray(born_tensors)))
        recorded_modes.append(
            {
                "mode": mode,
                "frequency": frequency,
                "displacement": displacement,
                "phonopy_intensity_e2_amu": intensity,
            }
        )
    return {
        "kind": "ir-born",
        "name": name,
        "elements": elements,
        "mode_count": len(elements) * 3,
        "born_tensors": born_tensors,
        "modes": recorded_modes,
    }


def raman_case(name, volume, modes):
    from spectroscopy.raman import (
        calculate_raman_activity_tensor,
        scalar_average_raman_activity_tensor,
    )

    recorded = []
    for frequency, eps_minus, eps_plus in modes:
        tensor = calculate_raman_activity_tensor(
            [np.asarray(eps_minus, dtype=float), np.asarray(eps_plus, dtype=float)],
            [-0.1, 0.1],
            volume,
            "finite_difference",
        )
        scalar = float(scalar_average_raman_activity_tensor(tensor))
        recorded.append(
            {
                "frequency": frequency,
                "epsilon_minus": eps_minus,
                "epsilon_plus": eps_plus,
                "phonopy_tensor": [[round(float(value), 15) for value in row] for row in tensor],
                "phonopy_scalar_activity": scalar,
            }
        )
    return {
        "kind": "raman",
        "name": name,
        "cell_volume": volume,
        "q_displacements": [-0.1, 0.1],
        "modes": recorded,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    try:
        import spectroscopy  # noqa: F401
    except ImportError as error:
        raise SystemExit(
            "install skelton-group/Phonopy-Spectroscopy lib on PYTHONPATH first"
        ) from error
    ir_cases = [
        ir_case(
            "diatomic",
            ["C", "H"],
            [
                (4, 2500.0, [[1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]]),
                (5, 3000.0, [[0.0, 1.0, 0.0], [0.5, -0.25, 0.0]]),
            ],
            [
                [[2.0, 0.0, 0.0], [0.0, 1.5, 0.0], [0.0, 0.0, 1.8]],
                [[-2.0, 0.1, 0.0], [0.1, -1.5, 0.0], [0.0, 0.0, -1.8]],
            ],
        ),
        ir_case(
            "water",
            ["O", "H", "H"],
            [
                (6, 1595.0, [[0.0, 0.0, 0.2], [0.0, 0.4, -0.2], [0.0, -0.4, -0.2]]),
                (7, 3657.0, [[0.3, 0.0, 0.0], [-0.5, 0.1, 0.0], [-0.5, -0.1, 0.0]]),
                (8, 3756.0, [[0.0, 0.3, 0.1], [0.0, -0.5, 0.2], [0.0, 0.5, 0.2]]),
            ],
            [
                [[-1.2, 0.05, 0.0], [0.05, -1.1, 0.02], [0.0, 0.02, -1.3]],
                [[0.6, -0.03, 0.01], [-0.03, 0.55, 0.02], [0.01, 0.02, 0.65]],
                [[0.6, 0.02, 0.0], [0.02, 0.55, -0.01], [0.0, -0.01, 0.65]],
            ],
        ),
    ]
    raman_cases = [
        raman_case(
            "three-modes",
            1000.0,
            [
                (
                    500.0,
                    [[2.0, 0.0, 0.0], [0.0, 2.0, 0.0], [0.0, 0.0, 2.0]],
                    [[2.1, 0.0, 0.0], [0.0, 2.1, 0.0], [0.0, 0.0, 2.1]],
                ),
                (
                    1000.0,
                    [[2.0, 0.0, 0.0], [0.0, 2.1, 0.0], [0.0, 0.0, 2.2]],
                    [[2.1, 0.02, 0.0], [0.02, 2.2, 0.0], [0.0, 0.0, 2.3]],
                ),
                (
                    1500.0,
                    [[1.9, 0.01, -0.02], [0.01, 2.0, 0.005], [-0.02, 0.005, 2.1]],
                    [[2.0, 0.03, -0.01], [0.03, 2.2, 0.02], [-0.01, 0.02, 2.3]],
                ),
            ],
        )
    ]
    document = common.envelope(
        generator="scripts/reference/materials/phonopy_spectroscopy.py",
        command="python scripts/reference/materials/phonopy_spectroscopy.py",
        inputs=[],
        tool_versions=common.versions("numpy", "xtalforge"),
        tolerances=TOLERANCES,
        cases=ir_cases + raman_cases,
    )
    document["tool_versions"]["phonopy-spectroscopy"] = (
        "skelton-group/Phonopy-Spectroscopy@316fbf4f45e2f8d134acf67374de905c705d7db7"
    )
    document["tool_versions"]["phonopy-spectroscopy-raman-scale"] = str(RAMAN_SCALE)
    return common.finish("materials", "phonopy_spectroscopy", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
