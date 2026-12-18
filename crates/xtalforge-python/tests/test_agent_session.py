"""Agent session surface (Task 24.14.1)."""

import json
from pathlib import Path

import xtalforge

ROOT = Path(__file__).resolve().parents[3]
NACL = (ROOT / "tests" / "corpus" / "simple" / "NaCl.cif").read_text()


def test_agent_session_loads_and_reports_documents() -> None:
    session = xtalforge.AgentSession()
    answer = json.loads(
        session.run(
            "load",
            json.dumps({"text": NACL, "format": "cif", "name": "nacl"}),
        )
    )
    assert answer["kind"] == "loaded"
    assert session.active_name() == "nacl"
    documents = json.loads(session.documents_json())
    assert documents[0]["n_sites"] == 2
    structure = json.loads(session.structure_json("nacl"))
    assert structure["name"]
    assert len(structure["sites"]) == 2


def test_agent_catalogue_and_script() -> None:
    verbs = json.loads(xtalforge.agent_verbs())
    assert len(verbs) >= 20
    capabilities = json.loads(xtalforge.agent_capabilities())
    assert capabilities["version"]
    script = json.dumps(
        [
            {"verb": "load", "arguments": {"text": NACL, "format": "cif", "name": "nacl"}},
            {"verb": "info", "arguments": {}},
        ]
    )
    answers = json.loads(xtalforge.agent_run(script))
    assert answers[0]["kind"] == "loaded"
    assert answers[1]["kind"] == "info"
