"""GSAS-II powder-indexing figure of merit reference (Task 24.5.13).

Runs GSAS-II 5.11.2 ``IndexPeaks`` and ``calc_M20`` on the committed
``tests/golden/phase-7/indexing/cells.json`` peak lists and cells and stores
the resulting ``M20`` and ``X20`` values. GSAS-II implements M20 as
``Q20 / (2 * sum |dQ|)`` over the first twenty observed peaks with its
``X20`` correction and does not provide the Smith-Snyder ``F_N`` figure; the
Rust test compares our ``F_N`` against the independent Python definition in
the golden file and documents the M20 convention conversion.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import math
import os
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

GOLDEN = common.ROOT / "tests" / "golden" / "phase-7" / "indexing" / "cells.json"
TOLERANCES = {
    "m20_relative": 1e-3,
    "f_n_relative": 1e-3,
}


def load_gsas():
    root = os.environ.get("GSAS2_ROOT")
    if not root:
        raise SystemExit("GSAS2_ROOT must point at a GSAS-II checkout")
    sys.path.insert(0, root)
    from GSASII import GSASIIindex, GSASIIlattice, GSASIIpath, GSASIIpwd, GSASIIspc

    try:
        version = importlib.metadata.version("gsas2pkg")
    except importlib.metadata.PackageNotFoundError:
        version = GSASIIpath.GetVersionTag() or str(GSASIIpath.GetVersionNumber())
    return version, GSASIIindex, GSASIIlattice, GSASIIpwd, GSASIIspc


def case_value(entry: dict, gsas) -> dict:
    version, index, lattice, pwd, spc = gsas
    cell = entry["cell"]
    wavelength = float(entry["wavelength"])
    positions = [float(value) for value in entry["peaks"]]
    a = lattice.cell2A(
        [
            float(cell["a"]),
            float(cell["b"]),
            float(cell["c"]),
            float(cell["alpha"]),
            float(cell["beta"]),
            float(cell["gamma"]),
        ]
    )
    symmetry = spc.SpcGroup("P 1")[1]
    d_min = wavelength / (2.0 * math.sin(math.radians(max(positions) / 2.0)))
    hkl = [list(map(float, row)) for row in pwd.getHKLpeak(d_min, symmetry, a, None)]
    peaks = []
    for two_theta in positions:
        d = wavelength / (2.0 * math.sin(math.radians(two_theta / 2.0)))
        peaks.append([two_theta, 1.0, True, False, 0.0, 0.0, 0.0, d, 0.0])
    indexed, peaks = index.IndexPeaks(peaks, hkl)
    m20, x20 = index.calc_M20(peaks, hkl, True)
    return {
        "name": entry["name"],
        "indexed": bool(indexed),
        "n_peaks": len(positions),
        "n_hkl": len(hkl),
        "m20": float(m20),
        "x20": int(x20),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    gsas = load_gsas()
    golden = json.loads(GOLDEN.read_text())
    cases = [case_value(entry, gsas) for entry in golden["cells"]]
    document = common.envelope(
        generator="scripts/reference/diffraction/indexing_gsas.py",
        command="GSAS2_ROOT=<gsas2-install> <python-with-gsas2> scripts/reference/diffraction/indexing_gsas.py",
        inputs=[GOLDEN],
        tool_versions={"gsas2pkg": gsas[0], "numpy": common.version_of("numpy")},
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "indexing_fom", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
