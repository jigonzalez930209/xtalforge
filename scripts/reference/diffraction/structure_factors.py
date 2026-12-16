"""Single-crystal structure factors against cctbx (Tasks 24.5.2/24.5.11).

cctbx supplies the IT92 form factors, the CIF-to-reciprocal-frame anisotropic
tensor conversion and the direct structure-factor sum. The generator expands
the raw CIF coordinates and tensors with the site-symmetry projection and
image rotation (`R U* R^T`) of the same CIF convention, builds a P1 structure
in cctbx and evaluates every reflection in the 5-80 degree Cu K-alpha window.
The committed fixture stores the resulting amplitudes and phases; the Rust
test matches them at 1e-6 relative amplitude and 1e-4 degree phase. Each case
also formats its reflections in SHELX HKLF 4 fixed columns and checks that
cctbx's `iotbx.shelx.hklf` reader recovers the exact indices and intensities.
"""

from __future__ import annotations

import argparse
import math
import re
import sys
import tempfile
from io import StringIO
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

from cctbx import adptbx, crystal, miller, xray  # noqa: E402
from iotbx import cif  # noqa: E402
from iotbx.shelx import hklf  # noqa: E402
from cctbx.array_family import flex  # noqa: E402
from cctbx.eltbx import xray_scattering  # noqa: E402
import numpy as np  # noqa: E402

FILES = [
    common.ROOT / "tests" / "corpus" / "simple" / "Si.cif",
    common.ROOT / "tests" / "corpus" / "simple" / "NaCl.cif",
    common.ROOT / "tests" / "corpus" / "simple" / "CaF2.cif",
    common.ROOT / "tests" / "materials" / "quartz.cif",
    common.ROOT / "tests" / "materials" / "calcite.cif",
    common.ROOT / "tests" / "corpus" / "simple" / "Al2O3.cif",
]
WAVELENGTH = 1.54184
TOLERANCES = {
    "amplitude_relative": 1e-6,
    "phase_deg": 1e-4,
    "intensity_relative": 1e-4,
    "hkl_intensity_absolute": 5.01e-3,
}


def neutral_cif(path: Path) -> str:
    text = path.read_text(encoding="utf-8")
    return re.sub(r"\b([A-Z][a-z]?)(?:\d*[+-])", r"\1", text)


def raw_atoms(path: Path):
    block = list(cif.reader(file_path=str(path)).model().values())[0]

    def values(tag: str) -> list[str]:
        value = block[tag]
        if isinstance(value, str):
            return [value]
        try:
            return [str(item) for item in value]
        except TypeError:
            return [str(value)]

    def number(text: str) -> float:
        return float(text.split("(")[0].strip("'\""))

    labels = values("_atom_site_label")
    x = [number(item) for item in values("_atom_site_fract_x")]
    y = [number(item) for item in values("_atom_site_fract_y")]
    z = [number(item) for item in values("_atom_site_fract_z")]
    return [(labels[index], (x[index], y[index], z[index])) for index in range(len(labels))]


def raw_sites(path: Path):
    block = list(cif.reader(file_path=str(path)).model().values())[0]

    def values(tag: str) -> list[str]:
        value = block[tag]
        if isinstance(value, str):
            return [value]
        try:
            return [str(item) for item in value]
        except TypeError:
            return [str(value)]

    def number(text: str) -> float:
        return float(text.split("(")[0].strip("'\""))

    labels = values("_atom_site_label")
    x = [number(item) for item in values("_atom_site_fract_x")]
    y = [number(item) for item in values("_atom_site_fract_y")]
    z = [number(item) for item in values("_atom_site_fract_z")]
    has_symbols = "_atom_site_type_symbol" in block
    symbols = values("_atom_site_type_symbol") if has_symbols else labels
    occupancies = (
        [number(item) for item in values("_atom_site_occupancy")]
        if "_atom_site_occupancy" in block
        else [1.0] * len(labels)
    )
    iso_values = (
        [number(item) for item in values("_atom_site_U_iso_or_equiv")]
        if "_atom_site_U_iso_or_equiv" in block
        else [0.0] * len(labels)
    )
    aniso = {}
    if "_atom_site_aniso_label" in block:
        aniso_labels = values("_atom_site_aniso_label")
        columns = [
            [number(item) for item in values(f"_atom_site_aniso_U_{entry}")]
            for entry in (11, 22, 33, 12, 13, 23)
        ]
        for index, label in enumerate(aniso_labels):
            aniso[label] = tuple(column[index] for column in columns)
    sites = []
    for index, label in enumerate(labels):
        if has_symbols:
            symbol = re.sub(r"\d*[+-]$", "", symbols[index])
        else:
            match = re.match(r"[A-Za-z]+", label)
            symbol = match.group(0) if match else label
        sites.append(
            {
                "label": label,
                "element": symbol,
                "frac": (x[index], y[index], z[index]),
                "occupancy": occupancies[index],
                "u_iso": iso_values[index],
                "u_cif": aniso.get(label),
            }
        )
    return sites


def rotate_ustar(tensor: np.ndarray, rotation: np.ndarray) -> np.ndarray:
    return rotation @ tensor @ rotation.T


def raw_p1_structure(path: Path):
    with tempfile.TemporaryDirectory() as directory:
        temporary = Path(directory) / "input.cif"
        temporary.write_text(neutral_cif(path), encoding="utf-8")
        parsed = list(xray.structure.from_cif(file_path=str(temporary)).values())[0]
    cell = parsed.unit_cell()
    symmetry = parsed.crystal_symmetry()
    orth = np.array(cell.orthogonalization_matrix()).reshape(3, 3)
    operations = list(parsed.space_group().all_ops())
    sites = raw_sites(path)
    images = []
    for site in sites:
        frac = np.array(site["frac"], dtype=float)
        u_star = None
        if site["u_cif"] is not None:
            entries = tuple(float(value) for value in adptbx.u_cif_as_u_star(cell, site["u_cif"]))
            base = np.array(
                [
                    [entries[0], entries[3], entries[4]],
                    [entries[3], entries[1], entries[5]],
                    [entries[4], entries[5], entries[2]],
                ]
            )
            projected = np.zeros((3, 3))
            count = 0
            for operation in operations:
                rotation = np.array(operation.r().as_double()).reshape(3, 3)
                translation = np.array(operation.t().as_double())
                mapped = rotation @ frac + translation
                delta = mapped - frac
                delta -= np.round(delta)
                if float(np.linalg.norm(orth @ delta)) <= 0.05:
                    projected += rotate_ustar(base, rotation)
                    count += 1
            u_star = projected / count if count else base
        for operation in operations:
            rotation = np.array(operation.r().as_double()).reshape(3, 3)
            translation = np.array(operation.t().as_double())
            position = rotation @ frac + translation
            position = position - np.floor(position)
            duplicate = False
            for image in images:
                if image["element"] != site["element"]:
                    continue
                delta = position - np.array(image["frac"])
                delta -= np.round(delta)
                if float(np.linalg.norm(orth @ delta)) <= 0.05:
                    duplicate = True
                    break
            if duplicate:
                continue
            images.append(
                {
                    "label": site["label"],
                    "element": site["element"],
                    "frac": tuple(float(value) for value in position),
                    "occupancy": site["occupancy"],
                    "u_star": None if u_star is None else rotate_ustar(u_star, rotation),
                    "u_iso": site["u_iso"],
                }
            )
    scatterers = []
    for image in images:
        if image["u_star"] is None:
            u = float(image["u_iso"])
        else:
            tensor = image["u_star"]
            u = tuple(
                float(value)
                for value in (
                    tensor[0, 0],
                    tensor[1, 1],
                    tensor[2, 2],
                    tensor[0, 1],
                    tensor[0, 2],
                    tensor[1, 2],
                )
            )
        scatterers.append(
            xray.scatterer(
                label=image["label"],
                site=image["frac"],
                u=u,
                occupancy=image["occupancy"],
                scattering_type=image["element"],
            )
        )
    result = xray.structure(
        crystal_symmetry=crystal.symmetry(
            unit_cell=cell,
            space_group="P 1",
        ),
        scatterers=flex.xray_scatterer(scatterers),
    )
    result.scattering_type_registry(table="it1992")
    return result, symmetry


def total_scattering(structure) -> float:
    total = 0.0
    for scatterer in structure.scatterers():
        symbol = scatterer.element_symbol(exact=False)
        form = float(xray_scattering.it1992(symbol).fetch().at_x(0.0))
        total += float(scatterer.occupancy) * form
    return total


def case_for(path: Path) -> dict:
    structure, _ = raw_p1_structure(path)
    cell = structure.unit_cell()
    parameters = cell.parameters()
    d_min = WAVELENGTH / (2.0 * math.sin(math.radians(40.0)))
    limits = [
        int(math.ceil(parameters[index] / d_min)) + 1 for index in range(3)
    ]
    hkls = []
    for h in range(-limits[0], limits[0] + 1):
        for k in range(-limits[1], limits[1] + 1):
            for l in range(-limits[2], limits[2] + 1):
                if h == 0 and k == 0 and l == 0:
                    continue
                d = float(cell.d((h, k, l)))
                sine = WAVELENGTH / (2.0 * d)
                if sine >= 1.0:
                    continue
                two_theta = math.degrees(2.0 * math.asin(sine))
                if two_theta < 5.0 or two_theta > 80.0:
                    continue
                hkls.append((h, k, l))
    miller_set = miller.set(
        structure.crystal_symmetry(),
        flex.miller_index(hkls),
        anomalous_flag=False,
    )
    array = miller.array(miller_set, flex.double([1.0] * len(hkls)))
    calculated = array.structure_factors_from_scatterers(
        xray_structure=structure, algorithm="direct"
    ).f_calc()
    values = {
        tuple(int(value) for value in hkl): complex(value)
        for hkl, value in zip(calculated.indices(), calculated.data())
    }
    cutoff = 1e-6 * total_scattering(structure)
    reflections = []
    for hkl in hkls:
        value = values[hkl]
        if abs(value) <= cutoff:
            continue
        d = float(cell.d(hkl))
        sine = WAVELENGTH / (2.0 * d)
        two_theta = math.degrees(2.0 * math.asin(sine))
        reflections.append(
            {
                "hkl": list(hkl),
                "d": d,
                "two_theta": two_theta,
                "real": value.real,
                "imaginary": value.imag,
                "amplitude_squared": abs(value) ** 2,
            }
        )
    records = "".join(
        f"{item['hkl'][0]:4d}{item['hkl'][1]:4d}{item['hkl'][2]:4d}"
        f"{item['amplitude_squared']:8.2f}{math.sqrt(item['amplitude_squared']):8.2f}\n"
        for item in reflections
    )
    records += "   0   0   0    0.00    0.00\n"
    parsed = hklf.reader(file_object=StringIO(records))
    parsed_indices = [tuple(int(entry) for entry in index) for index in parsed.indices()]
    if parsed_indices != [tuple(item["hkl"]) for item in reflections]:
        raise RuntimeError(f"{path}: cctbx HKLF4 reader changed the indices")
    parsed_data = list(parsed.data())
    max_hkl_error = max(
        abs(float(value) - item["amplitude_squared"])
        for value, item in zip(parsed_data, reflections)
    )
    if max_hkl_error > TOLERANCES["hkl_intensity_absolute"]:
        raise RuntimeError(f"{path}: cctbx HKLF4 intensity error {max_hkl_error}")
    return {
        "file": path.relative_to(common.ROOT).as_posix(),
        "wavelength": WAVELENGTH,
        "reflections": reflections,
        "hkl_reader": {
            "tool": "iotbx.shelx.hklf",
            "rows": len(parsed_indices),
            "max_absolute_intensity_error": max_hkl_error,
        },
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = [case_for(path) for path in FILES]
    document = common.envelope(
        generator="scripts/reference/diffraction/structure_factors.py",
        command="python scripts/reference/diffraction/structure_factors.py",
        inputs=FILES,
        tool_versions=common.versions("cctbx-base"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("diffraction", "structure_factors", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
