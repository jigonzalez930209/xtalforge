"""Every agent verb result validates against its JSON Schema (Task 24.14.6)."""

import json
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
jsonschema = pytest.importorskip("jsonschema")

ROOT = Path(__file__).parents[3]
SCHEMA = ROOT / "tests" / "reference" / "agent" / "results.schema.json"
NACL = (ROOT / "tests" / "corpus" / "simple" / "NaCl.cif").read_text()
WORKFLOW = (
    ROOT / "crates" / "xtalforge-agent" / "tests" / "fixtures" / "workflow.json"
).read_text()


def test_every_verb_result_matches_its_json_schema(tmp_path: Path) -> None:
    schema = json.loads(SCHEMA.read_text(encoding="utf-8"))
    jsonschema.Draft202012Validator.check_schema(schema)
    validator = jsonschema.Draft202012Validator(schema)

    verbs = json.loads(xtalforge.agent_verbs())
    declared = {verb["name"] for verb in verbs}
    result_kinds = {verb["result"] for verb in verbs}
    schema_kinds = set()
    for reference in schema["oneOf"]:
        definition = schema["$defs"][reference["$ref"].split("/")[-1]]
        schema_kinds.add(definition["properties"]["kind"]["const"])
    assert result_kinds <= schema_kinds
    assert len(declared) == 29

    session = xtalforge.AgentSession()
    called: set[str] = set()

    def run(verb: str, arguments: dict | None = None) -> dict:
        answer = json.loads(session.run(verb, json.dumps(arguments or {})))
        validator.validate(answer)
        called.add(verb)
        return answer

    run("capabilities")
    assert run("list_documents")["documents"] == []
    loaded = run("load", {"text": NACL, "format": "cif", "name": "nacl"})
    assert loaded["document"]["formula"] == "Na4 Cl4"
    destination = tmp_path / "saved.cif"
    run("save", {"path": str(destination)})
    assert destination.is_file()
    run("info")
    run("diagnostics")
    run("supercell", {"repeats": [1, 1, 1]})
    run("wrap")
    run("hydrogens")
    run("symmetry")
    run("bonds")
    run("rings", {"max_size": 8})
    run("pxrd", {"two_theta_max": 30.0})
    run("porosity", {"spacing": 1.0, "probe_radius": 1.2})
    run("uff_energy")
    run("optimize", {"max_steps": 1})
    run("render", {"format": "svg", "width": 64, "height": 64})
    run("undo")
    run("redo")
    run("history")
    run("changes")
    props = run("workflow_schema")
    assert props["workflow_version"] == 1
    validated = run("workflow_validate", {"text": WORKFLOW})
    assert validated["kind"] == "workflow_validation"
    assert validated["valid"] is True
    invalid = run("workflow_validate", {"text": '{"workflow_version": 9}'})
    assert invalid["valid"] is False

    inputs = tmp_path / "inputs"
    inputs.mkdir()
    (inputs / "NaCl.cif").write_text(NACL)
    run(
        "workflow_run",
        {"text": WORKFLOW, "inputs": [str(inputs / "*.cif")], "jobs": 2},
    )

    options = {
        "composition": [["Na", 4], ["Cl", 4]],
        "space_groups": [225],
        "n_structures": 1,
        "seed": 40,
        "volume_per_atom": 22.0,
        "min_distance": 1.2,
        "max_attempts": 32,
        "relax": False,
        "relax_cell": False,
        "max_steps": 10,
        "deduplicate": False,
        "matcher": {
            "ltol": 0.2,
            "stol": 0.3,
            "angle_tol": 5.0,
            "comparator": "exact",
            "allow_supercell": True,
        },
        "minimizer": "fire",
    }
    run("search", {"kind": "random", "options": options, "chunk": 1})

    model = json.dumps(
        {
            "name": "constant",
            "weights": [0.0] * 50,
            "bias": 1.5,
            "mean": [],
            "scale": [],
        }
    )
    prediction = run("ml_predict", {"model": model, "features": "soap"})
    assert prediction["model"] == "constant"
    run(
        "ml_select",
        {
            "features": [[0.0], [1.0]],
            "uncertainties": [0.1, 0.9],
            "batch": 1,
        },
    )
    run("ml_append", {"key": "predicted", "value": 2.5})
    assert run("close")["documents"] == []
    assert called == declared
