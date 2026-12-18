"""PXRD against GSAS-II over the reference materials catalogue (Task 24.5.1).

Runs every material in ``tests/materials/materials.json`` through GSAS-II's
scriptable powder simulation at six radiations: Cu K-alpha (the weighted
K-alpha1/K-alpha2 average used by ``Radiation::CuKa``), Cu K-alpha1, Mo, Co,
Cr and a 0.5 A synchrotron wavelength.  To compare implementations of the same
model, the GSAS-II X-ray form-factor table is replaced by the committed IT92
coefficients used by the Rust engine and anomalous dispersion is set to zero;
the GSAS-II default 0.01 A^2 isotropic displacement for CIFs without an ADP
column is zeroed, and CIFs that name atoms only by label (for example
``O(1)``) have their neutral element inferred from the label.  Isotropic and
anisotropic CIF displacement parameters are otherwise used as published.

The peak tables are the ``Fcalc^2 * intensity_correction`` products grouped
at a common two-theta, normalised to the strongest reflection (100) and
filtered at 1e-3 of the maximum; reflections below that level are below the
normalised-intensity tolerance and include systematic-absence tails from
rounded special-position coordinates.
"""

from __future__ import annotations

import argparse
import importlib.metadata
import json
import os
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

ROOT = common.ROOT
MATERIALS = ROOT / "tests" / "materials" / "materials.json"
IT92_TABLE = ROOT / "crates" / "xtalforge-analysis" / "data" / "it92.json"
RADIATIONS = [
    ("cu-ka", 1.54184),
    ("cu-ka1", 1.540598),
    ("mo-ka", 0.71073),
    ("co-ka", 1.78897),
    ("cr-ka", 2.28970),
    ("synchrotron-0.5", 0.5),
]
TOLERANCES = {
    "position_deg": 1e-4,
    "intensity_relative": 1e-3,
    "reflection_threshold_relative": 1e-3,
}
INSTRUMENT = """\
            123456789012345678901234567890123456789012345678901234567890
INS   BANK      1
INS   HTYPE   PXCR
INS  1 ICONS  {wave:.7f}  0.000000       0.0         0           0.7    0       0.5
INS  1I HEAD  DUMMY INCIDENT SPECTRUM FOR X-RAY SIMULATION
INS  1I ITYP    0    0.0000  180.0000         1
INS  1PRCF1     1    6      0.01
INS  1PRCF11   2.000000E+00  -2.000000E+00   5.000000E+00   0.100000E+00
INS  1PRCF12   0.000000E+00   0.000000E+00   0.150000E-01   0.150000E-01
"""


def load_it92() -> dict[str, list[float]]:
    return json.loads(IT92_TABLE.read_text())["coefficients"]


def element_from_label(label: str, it92: dict[str, list[float]]) -> str:
    lower = label.lower()
    for symbol in sorted(it92, key=len, reverse=True):
        if lower.startswith(symbol.lower()):
            return symbol
    raise ValueError(f"cannot infer an element from atom label {label!r}")


def load_gsas():
    root = os.environ.get("GSAS2_ROOT")
    if root:
        sys.path.insert(0, root)
    try:
        from GSASII import (
            GSASIIElem,
            GSASIIpath,
            GSASIIscriptable,
            atmdata,
        )
    except ModuleNotFoundError as error:
        raise SystemExit(
            "GSAS-II is required; install it or set GSAS2_ROOT"
        ) from error
    GSASIIpath.SetBinaryPath()
    return GSASIIElem, GSASIIscriptable, atmdata


def patch_gsas(it92: dict[str, list[float]], element_module, atmdata) -> None:
    atomic_numbers = {
        symbol: int(atmdata.XrayFF[symbol]["Z"])
        for symbol in it92
        if symbol in atmdata.XrayFF
    }

    def entry(symbol: str) -> dict:
        values = it92[symbol]
        return {
            "Z": atomic_numbers[symbol],
            "fa": [float(value) for value in values[0:4]],
            "fb": [float(value) for value in values[4:8]],
            "fc": float(values[8]),
        }

    def get_fftable(atom_types):
        table = {}
        for atom_type in atom_types:
            base = element_module.StripValence(atom_type).capitalize()
            if base not in it92:
                base = element_from_label(atom_type, it92)
            values = entry(base)
            values["Symbol"] = atom_type.upper()
            table[atom_type] = values
        return table

    element_module.GetFFtable = get_fftable
    element_module.FPcalc = lambda _orbitals, _kev: (0.0, 0.0, 0.0)


def fix_phase(phase, text: str, it92: dict[str, list[float]], element_module, atmdata) -> None:
    import copy

    data = phase.data
    atoms = data["Atoms"]
    general = data["General"]
    has_type = "_atom_site_type_symbol" in text
    has_iso = (
        "_atom_site_U_iso_or_equiv" in text
        or "_atom_site_B_iso_or_equiv" in text
    )
    cx, ct, cs, cia = general["AtomPtrs"]
    changed = False
    for atom in atoms:
        if not has_type:
            atom[ct] = element_from_label(atom[0], it92)
            changed = True
        else:
            base = element_module.StripValence(atom[ct]).capitalize()
            if base not in it92:
                atom[ct] = element_from_label(atom[0], it92)
                changed = True
        if not has_iso:
            atom[cia + 1] = 0.0
    if not changed:
        return
    types = []
    for atom in atoms:
        if atom[ct] not in types:
            types.append(atom[ct])
    isotopes = general.get("Isotopes", {})
    isotope = general.get("Isotope", {})
    new_isotopes = {}
    new_isotope = {}
    noatoms = {}
    for atom_type in types:
        if atom_type in isotopes:
            new_isotopes[atom_type] = isotopes[atom_type]
            new_isotope[atom_type] = isotope.get(atom_type, "Nat. Abund.")
        else:
            base = element_module.StripValence(atom_type).capitalize()
            source = atmdata.AtmBlens.get(base + "_")
            if source is None:
                raise KeyError(f"no atom mass table entry for {atom_type!r}")
            new_isotopes[atom_type] = {
                "Nat. Abund.": {
                    "Mass": source["Mass"],
                    "SL": list(source["SL"]),
                    "SA": source["SA"],
                }
            }
            new_isotope[atom_type] = "Nat. Abund."
        noatoms[atom_type] = float(
            sum(atom[cs + 1] for atom in atoms if atom[ct] == atom_type)
        )
    general["AtomTypes"] = types
    general["Isotopes"] = new_isotopes
    general["Isotope"] = new_isotope
    general["NoAtoms"] = noatoms
    general["AtomMass"] = [
        new_isotopes[atom_type]["Nat. Abund."]["Mass"] for atom_type in types
    ]


def group_peaks(rows) -> list[dict]:
    merged: list[list[float]] = []
    for two_theta, multiplicity, intensity in rows:
        if merged and abs(two_theta - merged[-1][0]) <= 1e-6:
            merged[-1][1] += intensity
            merged[-1][2] += multiplicity
        else:
            merged.append([two_theta, intensity, float(multiplicity)])
    maximum = max((row[1] for row in merged), default=0.0)
    if maximum <= 0.0:
        raise ValueError("GSAS-II returned no intensity")
    threshold = maximum * TOLERANCES["reflection_threshold_relative"]
    peaks = []
    for two_theta, intensity, multiplicity in merged:
        if intensity < threshold:
            continue
        peaks.append(
            {
                "two_theta": round(two_theta, 8),
                "intensity": round(100.0 * intensity / maximum, 6),
                "multiplicity": int(round(multiplicity)),
            }
        )
    return peaks


def simulate(
    path: Path,
    wavelength: float,
    work: Path,
    gsas,
    it92: dict[str, list[float]],
) -> list[dict]:
    element_module, scriptable, atmdata = gsas
    text = path.read_text(errors="replace")
    instrument = work / "instrument.prm"
    instrument.write_text(INSTRUMENT.format(wave=wavelength))
    project = scriptable.G2Project(newgpx=str(work / "project.gpx"))
    phase = project.add_phase(str(path), phasename="phase")
    fix_phase(phase, text, it92, element_module, atmdata)
    histogram = project.add_simulated_powder_histogram(
        "hist", str(instrument), 5.0, 80.0, Tstep=0.05, phases=[phase]
    )
    parameters = project.data[histogram.name]["Instrument Parameters"][0]
    parameters["Zero"][0] = 0.0
    parameters["Zero"][1] = 0.0
    parameters["Polariz."][0] = 0.5
    parameters["Polariz."][1] = 0.5
    parameters["Azimuth"][0] = 0.0
    parameters["Azimuth"][1] = 0.0
    project.set_Controls("cycles", 0)
    project.refine()
    result = project.histogram(histogram.name)
    reflections = result.data["Reflection Lists"]["phase"]["RefList"]
    rows = [
        (float(row[5]), float(row[3]), float(row[9]) * float(row[11]))
        for row in reflections
    ]
    return group_peaks(rows)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    it92 = load_it92()
    gsas = load_gsas()
    patch_gsas(it92, gsas[0], gsas[2])
    materials = json.loads(MATERIALS.read_text())["materials"]
    cases = []
    inputs = [MATERIALS, IT92_TABLE]
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        for item in materials:
            path = ROOT / item["file"]
            inputs.append(path)
            for name, wavelength in RADIATIONS:
                peaks = simulate(path, wavelength, work, gsas, it92)
                cases.append(
                    {
                        "file": item["file"],
                        "radiation": name,
                        "wavelength": wavelength,
                        "peaks": peaks,
                    }
                )
    try:
        gsas_version = importlib.metadata.version("gsas2pkg")
    except importlib.metadata.PackageNotFoundError:
        gsas_version = "5.11.2"
    document = common.envelope(
        generator="scripts/reference/diffraction/pxrd_gsas.py",
        command=(
            "GSAS2_ROOT=<gsas2-install> <gsas2-python> "
            "scripts/reference/diffraction/pxrd_gsas.py"
        ),
        inputs=inputs,
        tool_versions={
            "gsas2pkg": gsas_version,
            "numpy": common.version_of("numpy"),
        },
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "pxrd_gsas", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
