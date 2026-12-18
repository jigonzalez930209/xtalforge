"""Compares repeated surface runs and native versus WASM within 1e-12.

Usage: python tests/surfaces/determinism.py RUN_DIRECTORY
The directory contains cli-{threads}-{a,b}.json, python-{threads}-{a,b}.json
and wasm-{a,b}.json files produced by scripts/check-determinism.sh.
"""

import json
import math
import sys
from pathlib import Path

DIRECTORY = Path(sys.argv[1])
THREAD_COUNTS = (1, 4)


def filename(surface, threads, run):
    if surface == "wasm":
        return f"wasm-{run}.json"
    return f"{surface}-{threads}-{run}.json"


def load(name):
    path = DIRECTORY / name
    return json.loads(path.read_text(encoding="utf-8"))


def identical(first, second, label):
    if first != second:
        raise SystemExit(f"determinism failure: {label} differs between runs")


def compare(first, second, path=""):
    if isinstance(first, dict) and isinstance(second, dict):
        if set(first) != set(second):
            return [(path or "/", f"keys {sorted(first)} vs {sorted(second)}")]
        differences = []
        for key in sorted(first):
            differences.extend(compare(first[key], second[key], f"{path}/{key}"))
        return differences
    if isinstance(first, list) and isinstance(second, list):
        if len(first) != len(second):
            return [(path or "/", f"length {len(first)} vs {len(second)}")]
        differences = []
        for index, (left, right) in enumerate(zip(first, second)):
            differences.extend(compare(left, right, f"{path}/{index}"))
        return differences
    if isinstance(first, bool) or isinstance(second, bool):
        return [] if first is second else [(path or "/", f"{first!r} vs {second!r}")]
    if isinstance(first, (int, float)) and isinstance(second, (int, float)):
        if first == second:
            return []
        tolerance = 1e-12 * max(1.0, abs(first), abs(second))
        if abs(first - second) <= tolerance:
            return []
        return [(path or "/", f"{first} vs {second} (difference {abs(first - second):.3e})")]
    return [] if first == second else [(path or "/", f"{first!r} vs {second!r}")]


def main() -> int:
    failures = []
    byte_outputs = {}
    for surface in ("cli", "python"):
        for threads in THREAD_COUNTS:
            for run in ("a", "b"):
                name = f"{surface}-{threads}-{run}.json"
                byte_outputs[name] = (DIRECTORY / name).read_bytes()
            if byte_outputs[f"{surface}-{threads}-a.json"] != byte_outputs[f"{surface}-{threads}-b.json"]:
                failures.append((surface, f"threads={threads} repeat differs bytewise"))
        if byte_outputs[f"{surface}-1-a.json"] != byte_outputs[f"{surface}-4-a.json"]:
            left = json.loads(byte_outputs[f"{surface}-1-a.json"])
            right = json.loads(byte_outputs[f"{surface}-4-a.json"])
            differences = compare(left, right, surface)
            if differences:
                failures.extend(differences)
            else:
                failures.append((surface, "1 vs 4 threads differs bytewise only within 1e-12"))
    for run in ("a", "b"):
        name = f"wasm-{run}.json"
        byte_outputs[name] = (DIRECTORY / name).read_bytes()
    if byte_outputs["wasm-a.json"] != byte_outputs["wasm-b.json"]:
        failures.append(("wasm", "repeat differs bytewise"))

    fields = 0
    worst = 0.0
    cli = load("cli-1-a.json")
    for sample, values in cli.items():
        keys = set().union(*(load(filename(surface, 1, "a"))[sample].keys() for surface in ("cli", "python", "wasm")))
        for key in sorted(keys):
            fields += 1
            reference = values.get(key)
            for surface in ("python", "wasm"):
                other = load(filename(surface, 1, "a"))[sample].get(key)
                differences = compare(reference, other, f"{surface}/{sample}/{key}")
                failures.extend(differences)
                if isinstance(reference, (int, float)) and not isinstance(reference, bool) and isinstance(other, (int, float)):
                    worst = max(worst, abs(reference - other))
    if failures:
        for location, message in failures[:20]:
            print(f"FAIL {location}: {message}")
        print(f"{len(failures)} determinism failures")
        return 1
    print(f"{fields} surface fields identical within 1e-12 native vs WASM (max absolute {worst:.3e}); repeated runs byte-identical")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
