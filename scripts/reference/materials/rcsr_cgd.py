"""RCSR CGD expansion, IZA codes and catenation fixtures (Task 24.8.5).

The RCSR 2019-06-01 CGD snapshot stores each net's asymmetric unit and space
group. This generator expands the 2,909 keyed entries with gemmi (3-D groups)
and the 17 plane-group operations for the layers, and records the counts the
Rust validation test must reproduce. The IZA entries name the four simplified
zeolite CIFs in the corpus and their RCSR codes; MFI is absent from the 2019
snapshot and is recorded as an expected miss. The catenation cases are the
published Blatov classes of the test nets in ``interpenetration_classes.rs``.
"""

from __future__ import annotations

import argparse
import gzip
import json
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CGD = "data/rcsr/RCSRnets-2019-06-01.cgd.gz"
RCSR_JSON = "data/rcsr/rcsr-2019-06-01.json.gz"
TOLERANCES = {
    "identification_exact": 0.5,
    "nodes_exact": 0.5,
    "edges_exact": 0.5,
    "sites_exact": 0.5,
    "class_exact": 0.5,
    "fold_exact": 0.5,
}

PLANE_LAYERS = {
    "p1": 1,
    "p2": 3,
    "pm": 11,
    "pg": 12,
    "cm": 13,
    "p2mm": 23,
    "p2mg": 24,
    "p2gg": 25,
    "c2mm": 26,
    "p4": 49,
    "p4mm": 55,
    "p4gm": 56,
    "p3": 65,
    "p3m1": 69,
    "p31m": 70,
    "p6": 73,
    "p6mm": 77,
}
IZA = [
    ("MFI", 10, []),
    ("LTA", 8, ["lta"]),
    ("FAU", 12, ["fau"]),
    ("SOD", 6, ["sod"]),
]
CATENATION = [
    {
        "kind": "catenation",
        "name": "pcu-twofold-translation",
        "net": "pcu",
        "shift": [0.5, 0.5, 0.5],
        "expected_class": 1,
        "expected_components": 2,
        "expected_fold": 2,
        "source": "Blatov et al., CrystEngComm 6 (2004) 377, class Ia translation pair; pcu-c",
    },
    {
        "kind": "catenation",
        "name": "inversion-pair",
        "expected_class": 2,
        "expected_components": 2,
        "expected_fold": 2,
        "source": "Blatov et al. (2004) class IIa inversion-related chains",
    },
    {
        "kind": "catenation",
        "name": "unrelated-pair",
        "expected_class": 3,
        "expected_components": 2,
        "expected_fold": 2,
        "source": "Blatov et al. (2004) class III unrelated chains",
    },
]


def blocks(text: str) -> list[list[str]]:
    found = []
    current = None
    for line in text.splitlines():
        stripped = line.strip()
        if not stripped or stripped.startswith("#"):
            continue
        head = stripped.split()[0].upper()
        if head == "CRYSTAL":
            current = []
        elif head == "END":
            if current is not None:
                found.append(current)
            current = None
        elif current is not None:
            current.append(line)
    return found


def parse_block(block: list[str]) -> tuple[str, str, list, list]:
    name = ""
    group = ""
    cell = None
    nodes = []
    edges = []
    pending = ""
    for line in block:
        tokens = line.split()
        if tokens[0].lower() in ("name", "group", "cell", "node", "atom", "edge"):
            pending = tokens[0].lower()
            rest = tokens[1:]
        else:
            rest = tokens
        if not rest:
            continue
        if pending == "name":
            name = rest[0]
        elif pending == "group":
            group = rest[0]
        elif pending == "cell":
            cell = [float(value) for value in rest]
        elif pending in ("node", "atom"):
            nodes.append((rest[0], [float(value) for value in rest[2:]]))
        elif pending == "edge":
            edges.append([float(value) for value in rest])
    return name, group, cell, (nodes, edges)


def operations(group: str, dim: int):
    import gemmi
    import xtalforge

    if dim == 2:
        key = group.lower().replace(" ", "")
        key = {"p4g": "p4gm", "pmm": "p2mm", "pmg": "p2mg", "pgg": "p2gg"}.get(
            key, key
        )
        number = PLANE_LAYERS[key]
        layer = next(entry for entry in xtalforge.layer_groups() if entry["number"] == number)
        return [
            (
                [
                    [op["rotation"][0][0], op["rotation"][0][1]],
                    [op["rotation"][1][0], op["rotation"][1][1]],
                ],
                [op["translation"][0], op["translation"][1]],
            )
            for op in layer["operations"]
        ]
    space_group = gemmi.find_spacegroup_by_name(group)
    if space_group is None:
        raise ValueError(f"unknown group {group}")
    result = []
    for op in space_group.operations():
        matrix = [[int(round(op.rot[i][j] / 24)) for j in range(3)] for i in range(3)]
        translation = [op.tran[i] / 24 for i in range(3)]
        result.append((matrix, translation))
    return result


def periodic_delta(first: float, second: float) -> float:
    return ((first - second + 0.5) % 1.0) - 0.5


def expand(name: str, group: str, cell, raw_nodes, raw_edges, tolerance: float = 1e-3):
    dim = (
        2
        if (cell is not None and len(cell) == 3)
        or (raw_nodes and len(raw_nodes[0][1]) == 2)
        else 3
    )
    ops = operations(group, dim)
    node_frac = {
        label: (frac + [0.0] if len(frac) == 2 else frac[:])
        for label, frac in raw_nodes
    }
    resolved = []
    for values in raw_edges:
        if len(values) == 2 * dim:
            first = values[:dim] + [0.0] * (3 - dim)
            second = values[dim:] + [0.0] * (3 - dim)
            resolved.append((first, second))
        elif len(values) == dim + 1:
            label = str(int(round(values[0])))
            first = node_frac[label][:]
            second = values[1:] + [0.0] * (3 - dim)
            resolved.append((first, second))
        else:
            raise ValueError(f"{name}: edge has {len(values)} values in {dim}D")
    wrapped = []

    def wrap(point):
        return [point[axis] % 1.0 if axis < dim else 0.0 for axis in range(3)]

    def find_or_add(point):
        point = wrap(point)
        for index, node in enumerate(wrapped):
            if all(
                abs(periodic_delta(point[axis], node[axis])) < tolerance
                for axis in range(dim)
            ):
                return index
        wrapped.append(point)
        return len(wrapped) - 1

    for _, frac in raw_nodes:
        source = frac + [0.0] if len(frac) == 2 else frac[:]
        for matrix, translation in ops:
            if dim == 2:
                image = [
                    matrix[0][0] * source[0] + matrix[0][1] * source[1] + translation[0],
                    matrix[1][0] * source[0] + matrix[1][1] * source[1] + translation[1],
                    0.0,
                ]
            else:
                image = [
                    sum(matrix[row][column] * source[column] for column in range(3))
                    + translation[row]
                    for row in range(3)
                ]
            find_or_add(image)

    def find_node(point):
        point = wrap(point)
        for index, node in enumerate(wrapped):
            if all(
                abs(periodic_delta(point[axis], node[axis])) < tolerance
                for axis in range(dim)
            ):
                return index
        raise ValueError(f"{name}: no node matches {point} in {group}")

    seen = set()
    edges = []
    for first, second in resolved:
        for matrix, translation in ops:
            images = []
            for point in (first, second):
                if dim == 2:
                    images.append(
                        [
                            matrix[0][0] * point[0]
                            + matrix[0][1] * point[1]
                            + translation[0],
                            matrix[1][0] * point[0]
                            + matrix[1][1] * point[1]
                            + translation[1],
                            0.0,
                        ]
                    )
                else:
                    images.append(
                        [
                            sum(matrix[row][column] * point[column] for column in range(3))
                            + translation[row]
                            for row in range(3)
                        ]
                    )
            a = find_node(images[0])
            b = find_node(images[1])
            shifts = []
            for target, image in ((a, images[0]), (b, images[1])):
                shifts.append(
                    [
                        int(round(image[axis] - wrapped[target][axis]))
                        for axis in range(dim)
                    ]
                )
            shift = [shifts[1][axis] - shifts[0][axis] for axis in range(dim)]
            if dim == 2:
                shift.append(0)
            candidate = (a, b, tuple(shift))
            reverse = (b, a, tuple(-value for value in shift))
            key = min(candidate, reverse)
            if key not in seen:
                seen.add(key)
                edges.append(key)
    return len(wrapped), len(edges)


def keyed_stats() -> dict:
    rows = json.loads(gzip.open(common.ROOT / RCSR_JSON, "rt").read())["nets"]
    keyed = {row[0]: row for row in rows if len(row) > 7 and row[7]}
    tokens = defaultdict(list)
    for row in rows:
        tokens[
            (
                row[1],
                tuple(sorted(tuple(sequence) for sequence in row[2])),
                tuple(sorted(row[3])),
            )
        ].append(row[0])
    ambiguous = {
        row[0]
        for row in rows
        if len(row) > 7
        and row[7]
        and len(
            tokens[
                (
                    row[1],
                    tuple(sorted(tuple(sequence) for sequence in row[2])),
                    tuple(sorted(row[3])),
                )
            ]
        )
        > 1
    }
    block_text = gzip.open(common.ROOT / CGD, "rt").read()
    total_nodes = 0
    total_edges = 0
    expanded = 0
    failed = 0
    for block in blocks(block_text):
        name, group, cell, (raw_nodes, raw_edges) = parse_block(block)
        if name not in keyed:
            continue
        try:
            try:
                nodes, edges = expand(name, group, cell, raw_nodes, raw_edges)
            except ValueError:
                nodes, edges = expand(name, group + ":2", cell, raw_nodes, raw_edges)
        except (KeyError, ValueError):
            failed += 1
            continue
        expanded += 1
        total_nodes += nodes
        total_edges += edges
    return {
        "kind": "rcsr_cgd",
        "keyed": len(keyed),
        "total_catalogue": len(rows),
        "expanded_keyed": expanded,
        "failed_keyed": failed,
        "ambiguous_keyed": len(ambiguous),
        "shared_tokens": sum(1 for names in tokens.values() if len(names) > 1),
        "total_nodes": total_nodes,
        "total_edges": total_edges,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    inputs = [common.ROOT / CGD, common.ROOT / RCSR_JSON]
    cases = [keyed_stats()]
    for name, channel, expected in IZA:
        path = common.ROOT / "tests" / "corpus" / "simple" / f"{name}.cif"
        inputs.append(path)
        cases.append(
            {
                "kind": "iza",
                "name": name,
                "file": path.relative_to(common.ROOT).as_posix(),
                "channel_size": channel,
                "expected_rcsr": expected,
            }
        )
    cases.extend(CATENATION)
    for name, expected_sites in (("MOF-5", 212), ("ZIF-8", 276)):
        path = common.ROOT / "tests" / "corpus" / "prepared" / f"{name}.cif"
        inputs.append(path)
        cases.append(
            {
                "kind": "mof_interpenetrate",
                "name": name,
                "file": path.relative_to(common.ROOT).as_posix(),
                "folds": 2,
                "expected_sites": expected_sites,
            }
        )
    document = common.envelope(
        generator="scripts/reference/materials/rcsr_cgd.py",
        command="python scripts/reference/materials/rcsr_cgd.py",
        inputs=inputs,
        tool_versions=common.versions("gemmi", "xtalforge"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "rcsr_cgd", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
