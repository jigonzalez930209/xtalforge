"""NIST SRM 640f and 660c measured-pattern peak positions (Task 24.5.1).

Downloads the two NIST powder-diffraction data archives on demand into
``target/measured/nist_srm/`` (the archives are not redistributed), extracts
the measured 2theta/intensity loop of each of the 20 patterns per SRM, and
fits the Cu K-alpha1 line position of the reflections listed in Table 1 of the
NIST certificates:

* SRM 640f (Si, Ge 111 incident monochromator, K-alpha1 only): a split
  pseudo-Voigt profile with linear local background.
* SRM 660c (LaB6, graphite post-sample monochromator, K-alpha1/K-alpha2):
  the K-alpha1 and K-alpha2 split pseudo-Voigt components share the exact
  Bragg separation computed from the K-alpha1 centre with
  lambda(K-alpha2) = 1.544426 A.

Only derived peak positions and metadata are committed in
``tests/reference/materials/srm_patterns.json``.  The certified cells and
Cu K-alpha1 wavelength come from ``srm_certificates.json``; the measured
patterns are compared against line positions calculated from those certified
cells after one fitted zero shift per pattern.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import re
import sys
import urllib.request
import zipfile
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

ROOT = common.ROOT
CERTIFICATES = ROOT / "tests/reference/materials/srm_certificates.json"
CACHE = ROOT / "target/measured/nist_srm"
SOURCES = {
    "SRM 640f": {
        "name": "srm640f.zip",
        "url": "https://data.nist.gov/od/ds/mds2-2251/srm640f_cifs_20200601a.zip",
        "sha256": "f135999e3c1639a9825b3d09c464756db569fab7d690ef028992daad8ffe0b96",
        "doublet": False,
        "reflections": [
            [1, 1, 1], [2, 2, 0], [3, 1, 1], [4, 0, 0], [3, 3, 1],
            [4, 2, 2], [5, 1, 1], [4, 4, 0], [5, 3, 1], [6, 2, 0],
            [5, 3, 3],
        ],
    },
    "SRM 660c": {
        "name": "srm660c.zip",
        "url": "https://data.nist.gov/od/ds/mds2-2315/srm_660c_cifs_20201029_081700.zip",
        "sha256": "92034d06498161db365420831fe35d91ec18bad4ed17385329a1761658da2c42",
        "doublet": True,
        "reflections": [
            [1, 0, 0], [1, 1, 0], [1, 1, 1], [2, 0, 0], [2, 1, 0],
            [2, 1, 1], [2, 2, 0], [3, 0, 0], [3, 1, 0], [3, 1, 1],
            [2, 2, 2], [3, 2, 0], [3, 2, 1], [4, 0, 0], [4, 1, 0],
            [3, 3, 0], [3, 3, 1], [4, 2, 0], [4, 2, 1], [3, 3, 2],
            [4, 2, 2], [5, 0, 0], [5, 1, 0], [5, 1, 1],
        ],
    },
}
WAVELENGTH_KA1 = 1.5405929
WAVELENGTH_KA2 = 1.544426
TOLERANCES = {
    "measured_position_deg": 0.025,
    "zero_shift_bound_deg": 0.1,
    "certified_position_deg": 1e-4,
}


def fetch(source: dict) -> bytes:
    CACHE.mkdir(parents=True, exist_ok=True)
    path = CACHE / source["name"]
    if not path.is_file():
        urllib.request.urlretrieve(source["url"], path)
    data = path.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != source["sha256"]:
        raise SystemExit(
            f"{path}: SHA-256 {digest} does not match archive record {source['sha256']}"
        )
    return data


def pattern_block(text: str) -> tuple[np.ndarray, np.ndarray]:
    lines = text.splitlines()
    index = 0
    while index < len(lines):
        if lines[index].strip() != "loop_":
            index += 1
            continue
        next_line = index + 1
        columns = []
        while next_line < len(lines) and lines[next_line].strip().startswith("_"):
            columns.append(lines[next_line].strip())
            next_line += 1
        if (
            "_pd_proc_2theta_corrected" in columns
            and "_pd_proc_intensity_total" in columns
        ):
            x_column = columns.index("_pd_proc_2theta_corrected")
            y_column = columns.index("_pd_proc_intensity_total")
            xs: list[float] = []
            ys: list[float] = []
            cursor = next_line
            while cursor < len(lines):
                line = lines[cursor].strip()
                if (
                    not line
                    or line.startswith("#")
                    or line.startswith("data_")
                    or line == "loop_"
                    or line.startswith("_")
                    or line.startswith(";")
                ):
                    break
                parts = line.split()
                if len(parts) < len(columns):
                    break
                try:
                    xs.append(float(parts[x_column]))
                    ys.append(float(parts[y_column]))
                except ValueError:
                    break
                cursor += 1
            return np.array(xs), np.array(ys)
        index += 1
    raise ValueError("CIF has no measured powder pattern loop")


def bragg(cell: list[float], hkl: list[int], wavelength: float) -> float:
    a = float(cell[0])
    d = a / math.sqrt(sum(value * value for value in hkl))
    return 2.0 * math.degrees(math.asin(wavelength / (2.0 * d)))


def ka2_position(two_theta: float) -> float:
    sine = math.sin(math.radians(two_theta / 2.0)) * WAVELENGTH_KA2 / WAVELENGTH_KA1
    if sine >= 1.0:
        return two_theta + 0.01
    return 2.0 * math.degrees(math.asin(sine))


def split_pv(x: np.ndarray, mu: float, left: float, right: float, eta: float):
    width = np.where(x <= mu, left, right)
    z = (x - mu) / width
    gaussian = np.exp(-4.0 * np.log(2.0) * z * z)
    lorentzian = 1.0 / (1.0 + 4.0 * z * z)
    return eta * lorentzian + (1.0 - eta) * gaussian


def fit_single(x: np.ndarray, y: np.ndarray, center: float) -> float | None:
    half = 0.35
    mask = (x > center - half) & (x < center + half)
    xs, ys = x[mask], y[mask]
    if len(xs) < 10:
        return None
    base = float(np.median(ys))
    peak = float(xs[int(np.argmax(ys))])
    if float(ys.max()) - base < 5.0:
        return None

    def residuals(p):
        amp, mu, left, right, eta, b0, b1 = p
        return b0 + b1 * (xs - center) + amp * split_pv(xs, mu, left, right, eta) - ys

    p0 = [max(ys) - base, peak, 0.07, 0.07, 0.5, base, 0.0]
    lower = [0, center - 0.7 * half, 0.003, 0.003, 0.0, -np.inf, -np.inf]
    upper = [np.inf, center + 0.7 * half, 2 * half, 2 * half, 1.0, np.inf, np.inf]
    solution = least_squares(
        residuals,
        p0,
        bounds=(lower, upper),
        max_nfev=3000,
        loss="soft_l1",
        f_scale=3.0,
    )
    return float(solution.x[1])


def fit_doublet(x: np.ndarray, y: np.ndarray, center: float) -> float | None:
    separation = ka2_position(center) - center
    mask = (x > center - 0.45) & (x < center + separation + 0.55)
    xs, ys = x[mask], y[mask]
    if len(xs) < 15:
        return None
    base = float(np.median(ys))
    peak = float(xs[int(np.argmax(ys))])

    def residuals(p):
        amp1, mu1, amp2, left, right, eta, b0, b1 = p
        mu2 = ka2_position(mu1)
        model = (
            b0
            + b1 * (xs - (center + separation / 2.0))
            + amp1 * split_pv(xs, mu1, left, right, eta)
            + amp2 * split_pv(xs, mu2, left, right, eta)
        )
        return model - ys

    p0 = [max(ys) - base, peak, max(ys) * 0.5 - base, 0.05, 0.05, 0.5, base, 0.0]
    lower = [0, center - 0.35, 0, 0.003, 0.003, 0.0, -np.inf, -np.inf]
    upper = [np.inf, center + 0.35, np.inf, 0.8, 0.8, 1.0, np.inf, np.inf]
    solution = least_squares(
        residuals,
        p0,
        bounds=(lower, upper),
        max_nfev=4000,
        loss="soft_l1",
        f_scale=3.0,
    )
    return float(solution.x[1])


def extract(case_id: str, source: dict, cell: list[float]) -> dict:
    archive = fetch(source)
    patterns = []
    with zipfile.ZipFile(CACHE / source["name"]) as bundle:
        names = sorted(
            name
            for name in bundle.namelist()
            if name.endswith(".cif") and not name.startswith("__MACOSX/")
        )
        if len(names) != 20:
            raise SystemExit(f"{case_id}: expected 20 CIFs in archive, found {len(names)}")
        for name in names:
            text = bundle.read(name).decode("utf-8", errors="replace")
            x, y = pattern_block(text)
            temperature = re.search(r"_pd_spec_temperature\s+([-0-9.eE+]+)", text)
            displacement = re.search(
                r"_pd_spec_vertical_displacement_mm\s+([-0-9.eE+]+)", text
            )
            peaks = []
            for hkl in source["reflections"]:
                center = bragg(cell, hkl, WAVELENGTH_KA1)
                if center < x[0] or center > x[-1]:
                    continue
                position = (
                    fit_doublet(x, y, center)
                    if source["doublet"]
                    else fit_single(x, y, center)
                )
                if position is None:
                    raise SystemExit(f"{case_id} {name}: fit failed for {hkl}")
                peaks.append(
                    {"hkl": hkl, "observed_two_theta": round(position, 5)}
                )
            patterns.append(
                {
                    "file": name,
                    "temperature_C": float(temperature.group(1))
                    if temperature
                    else None,
                    "vertical_displacement_mm": float(displacement.group(1))
                    if displacement
                    else None,
                    "peaks": peaks,
                }
            )
    return {
        "id": case_id,
        "archive": source["url"],
        "archive_sha256": source["sha256"],
        "patterns": patterns,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    certificates = json.loads(CERTIFICATES.read_text())["cases"]
    by_id = {case["id"]: case for case in certificates}
    cases = []
    for case_id, source in SOURCES.items():
        certificate = by_id[case_id]
        case = extract(case_id, source, certificate["cell"])
        case["material"] = certificate["material"]
        case["certificate_url"] = certificate["certificate_url"]
        case["cell"] = certificate["cell"]
        case["uncertainty_A"] = certificate["uncertainty_A"]
        case["wavelength_A"] = certificate["wavelength_A"]
        cases.append(case)
    document = common.envelope(
        generator="scripts/reference/materials/srm_patterns.py",
        command="python scripts/reference/materials/srm_patterns.py",
        inputs=[CERTIFICATES],
        tool_versions=common.versions("numpy", "scipy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "srm_patterns", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
