"""IR/Raman selection rules from the point group (Task 24.10.9)."""

import math
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")

ROOT = Path(__file__).parents[3]
WATER = (ROOT / "tests" / "materials" / "molecules" / "water.xyz").read_text(
    encoding="utf-8"
)


def methane() -> str:
    a = 1.09 / math.sqrt(3.0)
    return f"""5
methane
C 0 0 0
H {a} {a} {a}
H {a} {-a} {-a}
H {-a} {a} {-a}
H {-a} {-a} {a}
"""


def sf6() -> str:
    length = 1.56
    return f"""7
sf6
S 0 0 0
F {length} 0 0
F {-length} 0 0
F 0 {length} 0
F 0 {-length} 0
F 0 0 {length}
F 0 0 {-length}
"""


def test_selection_rules_match_group_theory() -> None:
    water = xtalforge.ff_selection_rules(WATER)
    assert water["point_group"] == "C2v"
    assert water["ir_active"] == 3
    assert water["raman_active"] == 3
    assert water["mutual_exclusion"] is False
    assert len(water["activities"]) == 3

    methane_rules = xtalforge.ff_selection_rules(methane())
    assert methane_rules["point_group"] == "Td"
    assert methane_rules["ir_active"] == 6
    assert methane_rules["raman_active"] == 9
    assert methane_rules["mutual_exclusion"] is False

    sf6_rules = xtalforge.ff_selection_rules(sf6())
    assert sf6_rules["point_group"] == "Oh"
    assert sf6_rules["ir_active"] == 6
    assert sf6_rules["raman_active"] == 6
    assert sf6_rules["mutual_exclusion"] is True
    assert all(
        not (activity["ir"] and activity["raman"])
        for activity in sf6_rules["activities"]
    )
