"""Maximal translationengleiche subgroups from cctbx (Task 24.3.4).

The cctbx ``sgtbx.subgroups`` two-generator enumeration misses some
intermediate groups, so maximality is taken from the complete subgroup graph
that ``cctbx.sgtbx.pointgroup_tools`` builds from the primitive setting. Each
subgroup is recorded as a canonical operation set (conjugated by every parent
operation) so the consumer can compare settings exactly.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

# Default Hall settings used by cctbx's ``space_group_info(number=...)``.
HALLS = {2: 2, 14: 81, 62: 292, 141: 427, 167: 460, 225: 523, 227: 526}
TOLERANCES = {"subgroup_count_exact": 0.5, "operation_set_exact": 0.5}


def reverse_graph(edges: dict) -> dict:
    result: dict[str, list[str]] = {}
    for node, targets in edges.items():
        for target in targets:
            if target is not None:
                result.setdefault(target, []).append(node)
    return result


def maximal_direct(direct: list[str], reverse: dict) -> list[str]:
    return [
        candidate
        for candidate in direct
        if not any(
            other != candidate and candidate in reverse.get(other, [])
            for other in direct
        )
    ]


def canonical(operations, parent_operations) -> tuple[str, ...]:
    best = None
    for parent in parent_operations:
        inverse = parent.inverse()
        key = tuple(
            sorted(
                str(parent.multiply(operation).multiply(inverse).mod_positive())
                for operation in operations
            )
        )
        if best is None or key < best:
            best = key
    assert best is not None
    return best


def maximal_subgroups(hall_symbol: str) -> list[dict]:
    from cctbx import sgtbx
    from cctbx.sgtbx import pointgroup_tools

    group = sgtbx.space_group(hall_symbol=hall_symbol)
    info = sgtbx.space_group_info(group=group)
    primitive = info.change_basis(info.change_of_basis_op_to_primitive_setting())
    primitive_group = primitive.group()
    graph = pointgroup_tools.point_group_graph(
        sgtbx.space_group_info("P1").group(), primitive_group, False, True
    )
    reverse = reverse_graph(graph.graph.o)
    top = str(sgtbx.space_group_info(group=primitive_group))
    direct = sorted(set(reverse.get(top, [])))
    parent_operations = list(primitive_group)
    seen: dict[tuple[str, ...], dict] = {}
    for symbol in maximal_direct(direct, reverse):
        subgroup = sgtbx.space_group_info(symbol=symbol).group()
        key = canonical(list(subgroup), parent_operations)
        if key in seen:
            continue
        seen[key] = {
            "index": primitive_group.order_z() // subgroup.order_z(),
            "order": subgroup.order_z(),
            "operations": list(key),
        }
    return sorted(seen.values(), key=lambda item: (item["index"], item["operations"]))


def build() -> list[dict]:
    records = {
        case["hall_number"]: case
        for case in json.loads(
            (common.ROOT / "tests/reference/symmetry/hall_operations.json").read_text()
        )["cases"]
    }
    cases = []
    for number, hall in HALLS.items():
        cases.append(
            {
                "parent_number": number,
                "parent_hall_number": hall,
                "hall_symbol": records[hall]["hall_symbol"],
                "maximal_translationengleiche": maximal_subgroups(
                    records[hall]["hall_symbol"]
                ),
            }
        )
    return cases


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    document = common.envelope(
        generator="scripts/reference/symmetry/subgroups.py",
        command="python scripts/reference/symmetry/subgroups.py",
        inputs=["tests/reference/symmetry/hall_operations.json"],
        tool_versions=common.versions("cctbx-base"),
        tolerances=TOLERANCES,
        cases=build(),
    )
    return common.finish("symmetry", "subgroups", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
