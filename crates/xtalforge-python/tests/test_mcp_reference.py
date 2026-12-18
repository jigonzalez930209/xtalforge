"""MCP protocol conformance with the reference Python client (Task 24.14.6)."""

import json
from pathlib import Path

import pytest

jsonschema = pytest.importorskip("jsonschema")
mcp = pytest.importorskip("mcp")
anyio = pytest.importorskip("anyio")

from mcp.client.session import ClientSession  # noqa: E402
from mcp.client.stdio import StdioServerParameters, stdio_client  # noqa: E402

ROOT = Path(__file__).parents[3]
NACL = (ROOT / "tests" / "corpus" / "simple" / "NaCl.cif").read_text()
SCHEMA = ROOT / "tests" / "reference" / "agent" / "results.schema.json"


def test_mcp_reference_client_conformance() -> None:
    xtalforge = pytest.importorskip("xtalforge")
    binary = ROOT / "target" / "debug" / "xtalforge"
    if not binary.is_file():
        pytest.skip("the debug CLI is not built")
    schema = json.loads(SCHEMA.read_text(encoding="utf-8"))
    validator = jsonschema.Draft202012Validator(schema)
    catalogue = {verb["name"] for verb in json.loads(xtalforge.agent_verbs())}

    async def scenario() -> None:
        parameters = StdioServerParameters(command=str(binary), args=["mcp"])
        async with stdio_client(parameters) as (read_stream, write_stream):
            async with ClientSession(read_stream, write_stream) as session:
                initialized = await session.initialize()
                assert initialized.protocol_version == "2024-11-05"
                assert initialized.server_info.name == "xtalforge"
                listed = await session.list_tools()
                tools = listed.tools
                assert {tool.name for tool in tools} == catalogue
                assert len(tools) == 29
                for tool in tools:
                    jsonschema.Draft202012Validator.check_schema(tool.input_schema)

                loaded = await session.call_tool(
                    "load",
                    {"text": NACL, "format": "cif", "name": "nacl"},
                )
                assert not loaded.is_error
                answer = json.loads(loaded.content[0].text)
                validator.validate(answer)
                assert answer["kind"] == "loaded"

                info = await session.call_tool("info", {})
                assert not info.is_error
                answer = json.loads(info.content[0].text)
                validator.validate(answer)
                assert answer["inspection"]["summary"]["formula"] == "Na4 Cl4"

                validated = await session.call_tool(
                    "workflow_validate",
                    {"text": '{"workflow_version": 9}'},
                )
                assert not validated.is_error
                answer = json.loads(validated.content[0].text)
                validator.validate(answer)
                assert answer["kind"] == "workflow_validation"
                assert answer["valid"] is False

                missing = await session.call_tool("load", {})
                assert missing.is_error
                error = json.loads(missing.content[0].text)
                assert error["code"] == "invalid_argument"

                unknown = await session.call_tool("teleport", {})
                assert unknown.is_error
                error = json.loads(unknown.content[0].text)
                assert error["code"] == "unknown_verb"

    anyio.run(scenario)
