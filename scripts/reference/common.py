"""Shared provenance helpers for the committed reference fixtures.

Every generator under ``scripts/reference/`` calls :func:`finish` with the
domain, the case list and the inputs it read. The helper writes
``tests/reference/<domain>/<name>.json`` with the envelope defined by
``tests/reference/schema.json``. Run with ``--check`` to regenerate in memory
and compare byte for byte with the committed file (Task 24.0.1).
"""

from __future__ import annotations

import hashlib
import importlib.metadata
import json
import os
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
REFERENCE = ROOT / "tests" / "reference"


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def version_of(distribution: str) -> str:
    """Returns the installed version or ``absent`` (never raises)."""
    try:
        return importlib.metadata.version(distribution)
    except importlib.metadata.PackageNotFoundError:
        return "absent"


def versions(*distributions: str) -> dict[str, str]:
    """Returns a deterministic ``name -> version`` map for the given packages."""
    table = {}
    for name in sorted(distributions):
        table[name] = version_of(name)
    return table


def reference_date() -> str:
    """Deterministic creation date: ``SOURCE_DATE_EPOCH`` or the git commit date.

    Never the wall clock, so a fresh container reproduces the same bytes.
    """
    epoch = os.environ.get("SOURCE_DATE_EPOCH")
    if epoch:
        try:
            import datetime

            return datetime.datetime.fromtimestamp(
                int(epoch), tz=datetime.timezone.utc
            ).strftime("%Y-%m-%d")
        except ValueError:
            pass
    try:
        out = subprocess.run(
            ["git", "log", "-1", "--format=%cs"],
            cwd=ROOT,
            check=True,
            capture_output=True,
            text=True,
            timeout=10,
        ).stdout.strip()
        if out:
            return out
    except (OSError, subprocess.SubprocessError):
        pass
    return "1970-01-01"


def machine_label() -> str:
    """Deterministic machine label (override with ``XTALFORGE_REFERENCE_MACHINE``)."""
    return os.environ.get("XTALFORGE_REFERENCE_MACHINE", "reference-container")


def input_record(path: str | Path) -> dict[str, str]:
    relative = Path(path)
    if relative.is_absolute():
        relative = relative.resolve().relative_to(ROOT)
    absolute = ROOT / relative
    if not absolute.is_file():
        raise SystemExit(f"reference input is missing: {relative}")
    return {"path": relative.as_posix(), "sha256": sha256_file(absolute)}


def envelope(
    *,
    generator: str,
    command: str,
    inputs: list[str | Path],
    tool_versions: dict[str, str],
    tolerances: dict[str, float],
    cases: list[dict],
) -> dict:
    return {
        "generator": generator,
        "tool_versions": {key: str(value) for key, value in sorted(tool_versions.items())},
        "command": command,
        "inputs": sorted((input_record(path) for path in inputs), key=lambda item: item["path"]),
        "created": reference_date(),
        "machine": machine_label(),
        "tolerances": {key: float(value) for key, value in sorted(tolerances.items())},
        "cases": cases,
    }


def serialise(document: dict) -> str:
    return json.dumps(document, indent=2, ensure_ascii=False) + "\n"


def finish(
    domain: str,
    name: str,
    document: dict,
    *,
    check: bool,
) -> int:
    """Writes or verifies ``tests/reference/<domain>/<name>.json``."""
    path = REFERENCE / domain / f"{name}.json"
    text = serialise(document)
    if check:
        if not path.is_file():
            print(f"missing reference: {path.relative_to(ROOT)}", file=sys.stderr)
            return 1
        if path.read_text() != text:
            print(
                f"reference drift: {path.relative_to(ROOT)}; "
                "regenerate it and review the diff",
                file=sys.stderr,
            )
            return 1
        print(f"ok {path.relative_to(ROOT)}")
        return 0
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    print(f"wrote {path.relative_to(ROOT)} ({len(document['cases'])} cases)")
    return 0


def add_check_argument(parser) -> None:
    parser.add_argument(
        "--check",
        action="store_true",
        help="regenerate in memory and compare with the committed file",
    )
