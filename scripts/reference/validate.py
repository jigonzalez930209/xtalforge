"""Validation driver (Task 24.0.6).

Usage: scripts/validate.sh --tier unit|ci|full|campaign [--domain name]

Runs the committed reference generators in check mode, the Rust/Python/WASM
reference tests, and writes ``target/validation/report.json`` plus a Markdown
summary. ``scripts/gate.sh`` calls ``--tier ci``.
"""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "target" / "validation"
REFERENCE = ROOT / "scripts" / "reference"
DOMAINS = [
    path.parent.name
    for path in sorted(REFERENCE.glob("*/generate.py"))
]


def python_command() -> str:
    candidate = ROOT / ".venv" / "bin" / "python"
    if candidate.is_file():
        return str(candidate)
    return "python3"


def run(name: str, command: list[str], log: Path, env: dict[str, str] | None = None) -> dict:
    started = time.time()
    merged = dict(os.environ)
    merged.update(env or {})
    with log.open("w") as handle:
        completed = subprocess.run(
            command,
            cwd=ROOT,
            stdout=handle,
            stderr=subprocess.STDOUT,
            env=merged,
        )
    seconds = round(time.time() - started, 2)
    status = "pass" if completed.returncode == 0 else "fail"
    print(f"{status:4} {seconds:7.2f}s {name} (log: {log.relative_to(ROOT)})")
    return {
        "name": name,
        "command": " ".join(command),
        "status": status,
        "seconds": seconds,
        "log": str(log.relative_to(ROOT)),
        "exit": completed.returncode,
    }


def reference_checks(tier: str, domain: str | None) -> list[dict]:
    steps = []
    for generator in sorted(REFERENCE.glob("*/generate.py")):
        name = generator.parent.name
        if domain and name != domain:
            continue
        log = OUT / f"reference-{name}.log"
        steps.append(run(f"reference:{name}", [python_command(), str(generator), "--check"], log))
    for script, tier in (
        ("materials/fetch.py", "ci"),
        ("materials/variants.py", "ci"),
        ("materials/molecules.py", "ci"),
    ):
        if tier == "full" and tier not in {"ci", "full"}:
            continue
        if domain and domain != "materials":
            continue
        path = REFERENCE / script
        if not path.is_file():
            continue
        log = OUT / f"reference-{script.replace('/', '-')}.log"
        steps.append(run(f"reference:{script.replace('/', ':')}", [python_command(), str(path), "--check"], log))
    return steps


def rust_tests(tier: str, domain: str | None) -> list[dict]:
    if tier == "unit":
        return []
    steps = []
    manifest = ROOT / "crates" / "xtalforge-testkit" / "Cargo.toml"
    if manifest.is_file():
        steps.append(
            run(
                "rust:testkit",
                ["cargo", "test", "-p", "xtalforge-testkit"],
                OUT / "rust-testkit.log",
            )
        )
    # Validation tests carry a `validation` or `reference` token in their name;
    # the workspace-wide run in gate.sh covers the rest.
    for filter_name in ("validation", "reference"):
        steps.append(
            run(
                f"rust:{filter_name}",
                [
                    "cargo",
                    "test",
                    "--workspace",
                    "--all-features",
                    "--",
                    filter_name,
                ],
                OUT / f"rust-{filter_name}.log",
            )
        )
    return steps


def python_tests(tier: str, domain: str | None) -> list[dict]:
    if tier == "unit":
        return []
    tests = ROOT / "crates" / "xtalforge-python" / "tests"
    if not tests.is_dir():
        return []
    log = OUT / "python.log"
    return [
        run(
            "python:tests",
            [python_command(), "-m", "pytest", str(tests), "-q"],
            log,
        )
    ]


def environment(tier: str) -> list[dict]:
    if tier in {"unit", "ci"}:
        return []
    return [
        run(
            "environment",
            [str(REFERENCE / "check-env.sh"), "--strict"],
            OUT / "environment.log",
        )
    ]


def fuzz(tier: str, domain: str | None) -> list[dict]:
    if tier != "full":
        return []
    steps = []
    fuzz_script = REFERENCE / "fuzz.sh"
    if fuzz_script.is_file():
        steps.append(run("fuzz", [str(fuzz_script)], OUT / "fuzz.log"))
    coverage_script = REFERENCE / "check-coverage.sh"
    if coverage_script.is_file():
        steps.append(run("coverage", [str(coverage_script)], OUT / "coverage.log"))
    return steps


def campaign(tier: str, domain: str | None) -> list[dict]:
    if tier != "campaign":
        return []
    runner = REFERENCE / "campaign" / "run.py"
    if not runner.is_file():
        return []
    args = [python_command(), str(runner), "--tier", "campaign"]
    if domain:
        args += ["--domain", domain]
    return [run("campaign", args, OUT / "campaign.log")]


def measurements() -> int:
    path = OUT / "measurements.jsonl"
    if not path.is_file():
        return 0
    return sum(1 for _ in path.open())


def matrix_summary() -> dict:
    path = ROOT / "tests" / "reference" / "matrix.json"
    if not path.is_file():
        return {"capabilities": 0, "done": 0, "pending": 0}
    rows = json.loads(path.read_text()).get("capabilities", [])
    done = sum(1 for row in rows if row.get("status") == "done")
    return {"capabilities": len(rows), "done": done, "pending": len(rows) - done}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tier", choices=["unit", "ci", "full", "campaign"], default="ci")
    parser.add_argument("--domain", default=None)
    arguments = parser.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "measurements.jsonl").unlink(missing_ok=True)
    os.environ["XTALFORGE_RECORD_MEASUREMENTS"] = str(OUT / "measurements.jsonl")
    steps = []
    steps += environment(arguments.tier)
    steps += reference_checks(arguments.tier, arguments.domain)
    steps += rust_tests(arguments.tier, arguments.domain)
    steps += python_tests(arguments.tier, arguments.domain)
    steps += fuzz(arguments.tier, arguments.domain)
    steps += campaign(arguments.tier, arguments.domain)
    failed = [step for step in steps if step["status"] != "pass"]
    report = {
        "tier": arguments.tier,
        "domain": arguments.domain,
        "steps": steps,
        "failures": len(failed),
        "measurements": measurements(),
        "matrix": matrix_summary(),
    }
    (OUT / "report.json").write_text(json.dumps(report, indent=2) + "\n")
    lines = [
        f"# Validation report ({arguments.tier})",
        "",
        f"- Steps: {len(steps)}",
        f"- Failures: {len(failed)}",
        f"- Measurements: {report['measurements']}",
        f"- Matrix: {report['matrix']['done']}/{report['matrix']['capabilities']} done",
        "",
        "| Step | Status | Seconds | Log |",
        "|---|---|---|---|",
    ]
    for step in steps:
        lines.append(
            f"| {step['name']} | {step['status']} | {step['seconds']} | `{step['log']}` |"
        )
    (OUT / "report.md").write_text("\n".join(lines) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)}/report.json and report.md")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
