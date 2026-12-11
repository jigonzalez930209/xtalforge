"""Assertion-strength lint for the scientific tests (Task 24.0.5).

Flags a test function whose assertions are all weak: finiteness, `is_ok`,
`is_some`, emptiness, a bare length check or a bare sign check. Error-path
tests and an explicit allowlist (with a reason each) are exempt.

    python scripts/reference/check-test-strength.py            # check
    python scripts/reference/check-test-strength.py --update-baseline

The baseline lives in ``tests/reference/test-strength-baseline.json`` and may
only shrink; Task 24.15.2 empties it.
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BASELINE = ROOT / "tests" / "reference" / "test-strength-baseline.json"
ALLOWLIST = ROOT / "tests" / "reference" / "test-strength-allowlist.json"
TEST_DIRECTORIES = sorted((ROOT / "crates").glob("*/tests"))
ERROR_NAME = re.compile(r"(error|reject|invalid|fail|missing|bad|panic|refuse|unavailable)", re.I)
TEST_START = re.compile(r"#\[test\]")
FUNCTION = re.compile(r"\bfn\s+([A-Za-z_][A-Za-z0-9_]*)")
ASSERTION = re.compile(r"\bassert(?:_eq|_ne)?!\s*\(")
WEAK_PATTERNS = [
    ".is_finite()",
    ".is_ok()",
    ".is_some()",
    ".is_none()",
    ".is_empty()",
    "is_sign_positive()",
    "is_sign_negative()",
    ".len() > 0",
    ".len() >= 0",
    ".len() == 0",
    ".len() >=",
    ".len() <=",
    ".len() ==",
]


def balanced_body(text: str, start: int) -> str:
    depth = 0
    for index in range(start, len(text)):
        character = text[index]
        if character == "{":
            depth += 1
        elif character == "}":
            depth -= 1
            if depth == 0:
                return text[start + 1 : index]
    return text[start + 1 :]


def arguments(text: str, start: int) -> str:
    depth = 0
    for index in range(start, len(text)):
        character = text[index]
        if character == "(":
            depth += 1
        elif character == ")":
            depth -= 1
            if depth == 0:
                return text[start + 1 : index]
    return text[start + 1 :]


def weak_assertion(assertion: str) -> bool:
    if any(pattern in assertion for pattern in WEAK_PATTERNS):
        return True
    # A tolerance comparison is strong even when it also checks finiteness.
    if re.search(r"\.abs\(\)\s*[<>]=?|difference|tolerance|atol|rtol", assertion):
        return False
    # A bare sign check against zero is weak: assert!(energy < 0.0).
    if re.search(r"[<>]=?\s*-?0(?:\.0*)?(?:\s|$|\))", assertion):
        return True
    return False


def classify(body: str) -> tuple[int, int]:
    strong = 0
    weak = 0
    for match in ASSERTION.finditer(body):
        text = arguments(body, match.end() - 1)
        if weak_assertion(text):
            weak += 1
        else:
            strong += 1
    return strong, weak


def test_functions(path: Path) -> list[tuple[str, str, bool]]:
    text = path.read_text()
    results = []
    for marker in TEST_START.finditer(text):
        tail = text[marker.end() :]
        function = FUNCTION.search(tail)
        if not function:
            continue
        signature_end = tail.find("{", function.end())
        if signature_end < 0:
            continue
        attributes = text[marker.end() : marker.end() + function.start()]
        body = balanced_body(tail, signature_end)
        results.append((function.group(1), body, "should_panic" in attributes))
    return results


def offenders() -> dict[str, str]:
    found = {}
    for directory in TEST_DIRECTORIES:
        for path in sorted(directory.rglob("*.rs")):
            relative = path.relative_to(ROOT).as_posix()
            for name, body, should_panic in test_functions(path):
                if should_panic or ERROR_NAME.search(name):
                    continue
                strong, weak = classify(body)
                if weak > 0 and strong == 0:
                    found[f"{relative}::{name}"] = "weak only"
    return found


def allowlist() -> dict[str, str]:
    if not ALLOWLIST.is_file():
        return {}
    return json.loads(ALLOWLIST.read_text()).get("tests", {})


def main() -> int:
    update = "--update-baseline" in sys.argv[1:]
    current = offenders()
    allowed = allowlist()
    errors = 0
    for entry, reason in allowed.items():
        if not reason.strip():
            print(f"ALLOWLIST WITHOUT REASON: {entry}", file=sys.stderr)
            errors += 1
    current = {entry: reason for entry, reason in current.items() if entry not in allowed}
    if update:
        BASELINE.parent.mkdir(parents=True, exist_ok=True)
        BASELINE.write_text(
            json.dumps(
                {
                    "reason": "Task 24.0.5 baseline; may only shrink until 24.15.2 empties it",
                    "tests": dict(sorted(current.items())),
                },
                indent=2,
            )
            + "\n"
        )
        print(f"wrote {BASELINE.relative_to(ROOT)} ({len(current)} offenders)")
        return 0
    baseline = set()
    if BASELINE.is_file():
        baseline = set(json.loads(BASELINE.read_text()).get("tests", {}))
    new = sorted(set(current) - baseline)
    fixed = sorted(baseline - set(current))
    for entry in new:
        print(f"NEW WEAK TEST: {entry}", file=sys.stderr)
        errors += 1
    for entry in fixed:
        print(f"STALE BASELINE (remove it): {entry}", file=sys.stderr)
        errors += 1
    if errors == 0:
        print(f"OK: {len(current)} known weak tests, none new")
        return 0
    return 1


if __name__ == "__main__":
    raise SystemExit(main())
