"""Workflow documents validated by the independent jsonschema package."""

import json
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
jsonschema = pytest.importorskip("jsonschema")

ROOT = Path(__file__).parents[3]
FIXTURES = ROOT / "crates" / "xtalforge-agent" / "tests" / "fixtures"


def validator():
    schema = json.loads(xtalforge.workflow_schema())
    return jsonschema.Draft202012Validator(schema)


def test_json_and_yaml_workflow_documents_validate() -> None:
    document = json.loads((FIXTURES / "workflow.json").read_text(encoding="utf-8"))
    errors = list(validator().iter_errors(document))
    assert errors == []

    import yaml

    yaml_document = yaml.safe_load((FIXTURES / "workflow.yaml").read_text(encoding="utf-8"))
    assert yaml_document == document
    assert list(validator().iter_errors(yaml_document)) == []


def test_active_learning_workflow_validates() -> None:
    document = xtalforge.ml_active_workflow("al", "d.jsonl", "m.json", 4, 2)
    errors = list(validator().iter_errors(document))
    assert errors == []


def test_search_workflow_validates() -> None:
    document = xtalforge.search_workflow(
        "random", "seed.cif", {"n_structures": 3, "seed": 7}, "run.json", "out.json", "wf"
    )
    errors = list(validator().iter_errors(document))
    assert errors == []


def test_invalid_workflow_is_rejected_by_jsonschema() -> None:
    document = {"workflow_version": 1, "name": "x", "steps": [{"kind": "write"}]}
    errors = list(validator().iter_errors(document))
    assert errors
