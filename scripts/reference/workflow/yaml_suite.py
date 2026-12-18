"""Builds the yaml-test-suite conformance fixture for the workflow reader.

The official suite is not vendored. Run this script with a clone of
https://github.com/yaml/yaml-test-suite; the fixture records the commit, the
supported cases and one line for every skipped case.
"""

from __future__ import annotations

import argparse
import json
import subprocess
from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parents[3]
OUTPUT = ROOT / "tests" / "reference" / "workflow" / "yaml_test_suite.json"

# Cases whose YAML stays inside the documented subset. The Rust test parses
# every one of them and compares against the suite's JSON expectation.
SUPPORTED = [
    "229Q",
    "3ALJ",
    "3UYS",
    "4GC6",
    "54T7",
    "5C5M",
    "5KJE",
    "5NYZ",
    "65WH",
    "8QBE",
    "93JH",
    "98YD",
    "9FMG",
    "9J7A",
    "9SHH",
    "AZ63",
    "D88J",
    "D9TU",
    "DHP8",
    "FUP4",
    "J5UC",
    "J7VC",
    "K4SU",
    "KMK3",
    "MXS3",
    "Q88A",
    "RLU9",
    "SYW4",
    "TE2A",
    "UDR7",
    "YD5X",
]


def skip_reason(case: dict) -> str:
    tags = str(case.get("tags", ""))
    text = str(case.get("yaml", ""))
    if case.get("fail"):
        return "the suite expects this input to fail"
    if case.get("json") is None:
        return "the suite has no JSON expectation"
    if "tag" in tags or "!" in text:
        return "tags"
    if "&" in text or "*" in text:
        return "anchors and aliases"
    if any(line.rstrip().endswith(("|", ">")) for line in text.splitlines()):
        return "block scalars"
    if "---" in text.splitlines()[1:] or "..." in text.splitlines()[1:]:
        return "multiple documents"
    if "\n" in text.strip() and ("{" in text or "[" in text):
        return "multi-line flow collections"
    return "outside the documented subset"


def collect(suite: Path) -> tuple[str, list[dict], list[dict]]:
    commit = subprocess.run(
        ["git", "-C", str(suite), "rev-parse", "HEAD"],
        check=True,
        capture_output=True,
        text=True,
    ).stdout.strip()
    supported: list[dict] = []
    skipped: list[dict] = []
    for path in sorted((suite / "src").glob("*.yaml")):
        identifier = path.stem
        for index, document in enumerate(yaml.safe_load_all(path.read_text())):
            if not isinstance(document, list):
                continue
            for case in document:
                name = case.get("name", "")
                yaml_text = case.get("yaml", "")
                if identifier in SUPPORTED and case.get("json") is not None:
                    supported.append(
                        {
                            "id": identifier,
                            "name": name,
                            "yaml": yaml_text,
                            "json": case["json"],
                        }
                    )
                else:
                    skipped.append(
                        {
                            "id": identifier,
                            "name": name,
                            "reason": skip_reason(case),
                        }
                    )
    return commit, supported, skipped


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("suite", type=Path)
    arguments = parser.parse_args()
    commit, supported, skipped = collect(arguments.suite)
    found = {case["id"] for case in supported}
    missing = [identifier for identifier in SUPPORTED if identifier not in found]
    if missing:
        print(f"missing supported cases: {missing}")
        return 1
    document = {
        "schema_version": 1,
        "generator": "scripts/reference/workflow/yaml_suite.py",
        "source": "https://github.com/yaml/yaml-test-suite (MIT)",
        "suite_commit": commit,
        "tool_versions": {"pyyaml": yaml.__version__},
        "summary": {
            "supported": len(supported),
            "skipped": len(skipped),
            "total": len(supported) + len(skipped),
        },
        "supported": supported,
        "skipped": skipped,
    }
    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    OUTPUT.write_text(json.dumps(document, indent=1) + "\n")
    print(f"wrote {OUTPUT} ({document['summary']})")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
