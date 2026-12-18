"""Project, workspace and parameter-schema validation (Task 24.2.9)."""

from __future__ import annotations

import io
import json
import zipfile

import pytest
from jsonschema import Draft202012Validator

xtalforge = pytest.importorskip("xtalforge")

CIF = """data_Si
_cell_length_a 5.430941
_cell_length_b 5.430941
_cell_length_c 5.430941
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F d -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si 0 0 0
"""


def test_project_archive_is_a_valid_deterministic_zip() -> None:
    first = xtalforge.project_pack(CIF)
    second = xtalforge.project_pack(CIF)
    assert first == second
    with zipfile.ZipFile(io.BytesIO(first)) as archive:
        assert archive.testzip() is None
        names = archive.namelist()
        assert "structure.cif" in names
        assert "format.json" in names
        assert json.loads(archive.read("format.json"))["format_version"] == 1


def test_workspace_archive_is_a_valid_deterministic_zip() -> None:
    records = [
        {
            "id": "run-2",
            "module": "pxrd",
            "input": "Si.cif",
            "status": "Done",
            "outputs": [],
            "data": {},
            "created": 2,
        },
        {
            "id": "run-1",
            "module": "demo",
            "input": "Si.cif",
            "status": "Done",
            "outputs": [],
            "data": {},
            "created": 1,
        },
    ]
    text = json.dumps(records)
    first = xtalforge.workspace_archive(text)
    second = xtalforge.workspace_archive(text)
    assert first == second
    with zipfile.ZipFile(io.BytesIO(first)) as archive:
        assert archive.testzip() is None
        assert archive.namelist() == [
            "runs/run-1/run.json",
            "runs/run-2/run.json",
        ]
    assert xtalforge.workspace_read_archive(first) == ["run-1", "run-2"]


@pytest.mark.parametrize("name", ["symmetry", "pxrd", "uff"])
def test_param_schema_is_valid_json_schema(name: str) -> None:
    schema = xtalforge.param_schema(name)
    assert schema["$schema"] == "https://json-schema.org/draft/2020-12/schema"
    Draft202012Validator.check_schema(schema)
    defaults = {
        key: value["default"] for key, value in schema["properties"].items()
    }
    Draft202012Validator(schema).validate(defaults)


def test_param_choice_is_a_string_enum() -> None:
    schema = xtalforge.param_schema("uff")
    parameter_set = schema["properties"]["parameter_set"]
    assert parameter_set["type"] == "string"
    assert parameter_set["enum"] == ["uff", "uff4mof", "uff4mof-ii"]


def test_limit_boundaries_on_every_profile_and_budget() -> None:
    budgets = [
        "drawn",
        "supercell",
        "grid",
        "carbon",
        "nanotube",
        "graphene",
        "phonons",
        "hessian",
    ]
    for profile in ["standard", "generous", "warn_only", "huge"]:
        for budget in budgets:
            soft, hard = xtalforge.limits_bounds(profile, budget)
            assert xtalforge.limits_check(profile, budget, soft)["level"] == "ok"
            assert xtalforge.limits_check(profile, budget, soft + 1)["level"] == "warn"
            if hard is None:
                assert (
                    xtalforge.limits_check(profile, budget, 2**63)["level"] == "warn"
                )
            else:
                assert xtalforge.limits_check(profile, budget, hard)["level"] == "warn"
                assert (
                    xtalforge.limits_check(profile, budget, hard + 1)["level"]
                    == "refuse"
                )
    with pytest.raises(xtalforge.InputError):
        xtalforge.limits_bounds("standard", "nope")
