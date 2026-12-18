"""Builds the capability inventory from the real exports (Task 24.0.4).

The inventory is the union of:
  * the CLI subcommand tree, read from ``xtalforge ... --help``;
  * the Python ``.pyi`` stubs;
  * the WASM ``.d.ts`` when built, otherwise the ``#[wasm_bindgen]`` exports;
  * the rows of ``docs/api/parity.md``.

Nothing here trusts a hand-written list: a capability that exists on a
surface but not in the inventory is reported by ``check.py``.
"""

from __future__ import annotations

import re
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
CLI_BINARY = ROOT / "target" / "debug" / "xtalforge"
PYTHON_STUBS = ROOT / "crates" / "xtalforge-python" / "python" / "xtalforge"
WASM_TS = ROOT / "crates" / "xtalforge-wasm" / "pkg" / "xtalforge_wasm.d.ts"
WASM_SRC = ROOT / "crates" / "xtalforge-wasm" / "src"
PARITY = ROOT / "docs" / "api" / "parity.md"
PHASE24 = ROOT / "docs" / "roadmap" / "phase-24-validation.md"

COMMAND_LINE = re.compile(r"^  ([a-z][a-z0-9-]+)\s{2,}\S")
PY_DEFINITION = re.compile(r"^(?:def|class)\s+([A-Za-z_][A-Za-z0-9_]*)\b", re.MULTILINE)
WASM_ATTRIBUTE = re.compile(r"#\[wasm_bindgen(?:\(js_name\s*=\s*\"([^\"]+)\"\))?\]")
WASM_FUNCTION = re.compile(r"pub (?:async )?fn\s+([A-Za-z_][A-Za-z0-9_]*)\s*\(")


def ensure_cli() -> Path:
    if CLI_BINARY.is_file():
        return CLI_BINARY
    subprocess.run(
        ["cargo", "build", "--quiet", "-p", "xtalforge-cli"],
        cwd=ROOT,
        check=True,
        timeout=1800,
    )
    if not CLI_BINARY.is_file():
        raise SystemExit("the CLI binary is missing after cargo build")
    return CLI_BINARY


def help_text(path: tuple[str, ...]) -> str:
    binary = ensure_cli()
    result = subprocess.run(
        [str(binary), *path, "--help"],
        cwd=ROOT,
        capture_output=True,
        text=True,
        timeout=120,
    )
    return result.stdout


def subcommands(text: str) -> list[str]:
    names = []
    in_commands = False
    for line in text.splitlines():
        if line.strip() == "Commands:":
            in_commands = True
            continue
        if in_commands:
            if not line.strip():
                if names:
                    break
                continue
            match = COMMAND_LINE.match(line + "  ")
            if match:
                name = match.group(1)
                if name != "help":
                    names.append(name)
    return names


def cli_inventory() -> set[str]:
    found: set[str] = set()
    pending = [()]
    while pending:
        path = pending.pop()
        text = help_text(path)
        for name in subcommands(text):
            child = (*path, name)
            found.add("cli:" + " ".join(child))
            if len(child) < 4:
                pending.append(child)
    return found


def python_inventory() -> set[str]:
    names: set[str] = set()
    for stub in sorted(PYTHON_STUBS.rglob("*.pyi")):
        names.update(PY_DEFINITION.findall(stub.read_text()))
    return {"python:" + name for name in names}


def wasm_inventory() -> set[str]:
    names: set[str] = set()
    if WASM_TS.is_file():
        for match in re.finditer(r"function\s+([A-Za-z_][A-Za-z0-9_]*)", WASM_TS.read_text()):
            names.add(match.group(1))
        for match in re.finditer(r"class\s+([A-Za-z_][A-Za-z0-9_]*)", WASM_TS.read_text()):
            names.add(match.group(1))
    for source in sorted(WASM_SRC.rglob("*.rs")):
        text = source.read_text()
        for match in WASM_ATTRIBUTE.finditer(text):
            tail = text[match.end() : match.end() + 400]
            function = WASM_FUNCTION.search(tail)
            if not function:
                continue
            names.add(match.group(1) or function.group(1))
    return {"wasm:" + name for name in names}


def parity_inventory() -> set[str]:
    names = set()
    for line in PARITY.read_text().splitlines():
        if line.startswith("| `"):
            names.add("parity:" + line.split("`")[1])
    return names


def inventory() -> set[str]:
    return cli_inventory() | python_inventory() | wasm_inventory() | parity_inventory()


def appendix_map() -> dict[str, str]:
    """``capability -> subtask`` from the Phase 24 appendix."""
    mapping: dict[str, str] = {}
    in_appendix = False
    for line in PHASE24.read_text().splitlines():
        if line.startswith("## Appendix"):
            in_appendix = True
            continue
        if not in_appendix or not line.startswith("| 24."):
            continue
        cells = [cell.strip() for cell in line.strip("|").split("|")]
        if len(cells) < 2:
            continue
        subtask = cells[0]
        for capability in re.findall(r"`([^`]+)`", cells[1]):
            mapping[capability] = subtask
    return mapping


def parity_rows() -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    for line in PARITY.read_text().splitlines():
        if not line.startswith("| `"):
            continue
        cells = [cell.strip() for cell in line.strip("|").split("|")]
        if len(cells) < 7:
            continue
        capability = cells[0].strip("`")
        rows[capability] = {
            "phase": cells[1],
            "rust": cells[2],
            "cli": cells[3],
            "python": cells[4],
            "wasm": cells[5],
            "notes": cells[6],
        }
    return rows
