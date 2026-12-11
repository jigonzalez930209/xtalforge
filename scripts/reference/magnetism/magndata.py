"""MAGNDATA magnetic structures against spglib (Task 24.3.5).

The committed mcif files in ``tests/external/magndata`` are expanded with the
operations and moments they declare; spglib records the magnetic group and the
full atom/moment list. The fixture also carries four synthetic non-collinear
cells. Two downloaded entries whose parent-setting transformation could not be
expanded reliably are excluded and listed in the README.
"""

from __future__ import annotations

import argparse
import re
import sys
from pathlib import Path

import numpy as np
import spglib
from pymatgen.core import Element, Lattice
from pymatgen.core.operations import SymmOp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

DIRECTORY = common.ROOT / "tests" / "external" / "magndata"
SKIP = {"0.1026.mcif", "0.1043.mcif"}
TOLERANCES = {"symprec_A": 1e-3, "mag_symprec_muB": 0.1, "moment_muB": 1e-4}
SYNTHETIC = {
    "cubic_canted": {
        "lattice": np.eye(3) * 4.0,
        "positions": [[0, 0, 0], [0.5, 0.5, 0.5]],
        "moments": [[1, 0, 0], [0, 1, 0]],
    },
    "tetragonal_canted": {
        "lattice": np.diag([4.0, 4.0, 5.0]),
        "positions": [[0, 0, 0], [0.5, 0.5, 0.5]],
        "moments": [[1, 0, 0], [0, 0, 1]],
    },
    "orthorhombic_canted": {
        "lattice": np.diag([4.0, 5.0, 6.0]),
        "positions": [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]],
        "moments": [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]],
    },
    "tetragonal_4": {
        "lattice": np.diag([4.0, 4.0, 6.0]),
        "positions": [[0, 0, 0], [0.5, 0.5, 0], [0.5, 0, 0.5], [0, 0.5, 0.5]],
        "moments": [[1, 0, 0], [-1, 0, 0], [0, 1, 0], [0, -1, 0]],
    },
}


def loops(text: str):
    lines = text.splitlines()
    index = 0
    while index < len(lines):
        if lines[index].strip() == "loop_":
            index += 1
            headers = []
            while index < len(lines) and lines[index].strip().startswith("_"):
                headers.append(lines[index].strip())
                index += 1
            rows = []
            while (
                index < len(lines)
                and lines[index].strip()
                and not lines[index].strip().startswith(("loop_", "_", "data_", "#"))
            ):
                rows.append(lines[index].strip())
                index += 1
            yield headers, rows
        else:
            index += 1


def tag(text: str, key: str) -> str | None:
    match = re.search(r"^" + re.escape(key) + r"\s+(.+)$", text, re.M)
    return match.group(1).strip().strip("'\"") if match else None


def number(text: str | None) -> float:
    if text is None:
        raise ValueError("missing cell parameter")
    return float(re.sub(r"\(.*\)", "", text))


def parse(path: Path):
    text = path.read_text()
    lattice = Lattice.from_parameters(
        number(tag(text, "_cell_length_a")),
        number(tag(text, "_cell_length_b")),
        number(tag(text, "_cell_length_c")),
        number(tag(text, "_cell_angle_alpha")),
        number(tag(text, "_cell_angle_beta")),
        number(tag(text, "_cell_angle_gamma")),
    )
    sites = []
    moments = {}
    operations = []
    centering = []
    for headers, rows in loops(text):
        if any(h.startswith("_atom_site_label") for h in headers):
            columns = {h: i for i, h in enumerate(headers)}
            for row in rows:
                parts = row.split()
                label = parts[columns["_atom_site_label"]]
                element = parts[columns.get("_atom_site_type_symbol", columns["_atom_site_label"])]
                frac = [
                    float(
                        re.sub(r"\(.*\)", "", parts[columns["_atom_site_fract_" + axis]])
                        .replace("?", "0")
                    )
                    for axis in "xyz"
                ]
                sites.append((label, element, frac))
        elif any("_atom_site_moment" in h for h in headers):
            columns = {h: i for i, h in enumerate(headers)}

            def column(suffix):
                for header, position in columns.items():
                    if header.endswith(suffix):
                        return position
                return None

            ix, iy, iz = (
                column("crystalaxis_x"),
                column("crystalaxis_y"),
                column("crystalaxis_z"),
            )
            if ix is None:
                ix, iy, iz = column("cartn_x"), column("cartn_y"), column("cartn_z")
            for row in rows:
                parts = row.split()
                label = parts[column("_atom_site_moment.label")] if column(
                    "_atom_site_moment.label"
                ) is not None else parts[0]
                moments[label] = np.array(
                    [
                        float(parts[ix].split("(")[0]),
                        float(parts[iy].split("(")[0]),
                        float(parts[iz].split("(")[0]),
                    ]
                )
        elif any("_space_group_symop_magn_operation" in h for h in headers):
            position = next(i for i, h in enumerate(headers) if "xyz" in h)
            operations.extend(row.split()[position] for row in rows)
        elif any("_space_group_symop_magn_centering" in h for h in headers):
            position = next(i for i, h in enumerate(headers) if "xyz" in h)
            centering.extend(row.split()[position] for row in rows)

    def parse_operation(value: str):
        parts = [part.strip() for part in value.split(",")]
        time_reversal = parts[-1].startswith("-")
        return SymmOp.from_xyz_str(",".join(parts[:-1])), time_reversal

    base = [parse_operation(value) for value in operations]
    centers = [parse_operation(value)[0] for value in centering]
    if centers:
        composed = []
        for operation, time_reversal in base:
            for center in centers:
                composed.append(
                    (
                        SymmOp.from_rotation_and_translation(
                            operation.rotation_matrix,
                            operation.translation_vector + center.translation_vector,
                        ),
                        time_reversal,
                    )
                )
        base = composed
    return lattice, sites, moments, base, tag(text, "_space_group_magn.number_BNS")


def expand(lattice, sites, moments, operations, tolerance=1e-4):
    expanded = []
    for label, element, frac in sites:
        moment = moments.get(label, np.zeros(3))
        for operation, time_reversal in operations:
            rotation = np.array(operation.rotation_matrix)
            image = (rotation @ np.asarray(frac) + operation.translation_vector) % 1.0
            determinant = round(np.linalg.det(rotation))
            transformed = determinant * (rotation @ moment)
            if time_reversal:
                transformed = -transformed
            duplicate = False
            for existing_element, position, existing, _ in expanded:
                if existing_element != element:
                    continue
                if lattice.get_distance_and_image(position, image)[0] <= tolerance:
                    if np.max(np.abs(existing - transformed)) > tolerance:
                        raise RuntimeError(
                            f"moments differ at {np.round(image, 6).tolist()}"
                        )
                    duplicate = True
                    break
            if not duplicate:
                expanded.append((element, image, transformed, label))
    expanded.sort(key=lambda item: (item[0], tuple(np.round(item[1], 8))))
    return expanded


def operation_key(rotations, translations, time_reversals):
    keys = []
    for rotation, translation, time_reversal in zip(
        rotations, translations, time_reversals, strict=True
    ):
        flat = [int(value) for value in np.asarray(rotation).reshape(-1)]
        shifts = []
        for value in translation:
            shifted = round(float(value) % 1.0, 6)
            shifts.append(0.0 if shifted >= 1.0 else shifted)
        keys.append(
            ",".join(str(value) for value in flat)
            + "|"
            + ",".join(f"{value:.6f}" for value in shifts)
            + f"|{int(time_reversal)}"
        )
    return sorted(keys)


def dataset_case(name: str, file: str, expanded, dataset) -> dict:
    return {
        "name": name,
        "file": file,
        "bns_number": spglib.get_magnetic_spacegroup_type(dataset.uni_number).bns_number,
        "uni_number": int(dataset.uni_number),
        "n_operations": int(dataset.n_operations),
        "n_time_reversal": int(np.sum(dataset.time_reversals)),
        "operations": operation_key(
            dataset.rotations, dataset.translations, dataset.time_reversals
        ),
        "atoms": [
            {
                "element": element,
                "frac": [round(float(value), 8) for value in position],
                "moment": [round(float(value), 8) for value in moment],
            }
            for element, position, moment, _ in expanded
        ],
    }


def synthetic_case(name: str, definition: dict) -> dict:
    positions = np.array(definition["positions"])
    moments = np.array(definition["moments"])
    numbers = np.array([26] * len(positions))
    dataset = spglib.get_magnetic_symmetry_dataset(
        (definition["lattice"], positions, numbers, moments),
        is_axial=True,
        symprec=1e-3,
        mag_symprec=0.1,
    )
    expanded = [
        ("Fe", position, moment, name)
        for position, moment in zip(positions, moments, strict=True)
    ]
    case = dataset_case(name, "", expanded, dataset)
    case["synthetic"] = {
        "lattice": np.asarray(definition["lattice"]).tolist(),
        "positions": positions.tolist(),
        "moments": moments.tolist(),
    }
    return case


def build() -> tuple[list[dict], list[Path]]:
    cases = []
    inputs = []
    for path in sorted(DIRECTORY.glob("*.mcif")):
        if path.name in SKIP:
            continue
        lattice, sites, moments, operations, bns = parse(path)
        expanded = expand(lattice, sites, moments, operations)
        dataset = spglib.get_magnetic_symmetry_dataset(
            (
                np.array(lattice.matrix),
                np.array([item[1] for item in expanded]),
                np.array([Element(item[0]).Z for item in expanded]),
                np.array([item[2] for item in expanded]),
            ),
            is_axial=True,
            symprec=1e-3,
            mag_symprec=0.1,
        )
        if dataset is None:
            raise SystemExit(f"spglib failed for {path.name}")
        reference = spglib.get_magnetic_spacegroup_type(dataset.uni_number).bns_number
        if reference != bns:
            raise SystemExit(
                f"{path.name}: spglib BNS {reference}, mcif BNS {bns}"
            )
        cases.append(
            dataset_case(path.stem, path.relative_to(common.ROOT).as_posix(), expanded, dataset)
        )
        inputs.append(path)
    for name, definition in SYNTHETIC.items():
        cases.append(synthetic_case(name, definition))
    return cases, inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/magnetism/magndata.py",
        command="python scripts/reference/magnetism/magndata.py",
        inputs=inputs,
        tool_versions=common.versions("spglib", "pymatgen", "numpy"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("magnetism", "magndata", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
