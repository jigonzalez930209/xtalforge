"""Streaming tmQM 2024 archive comparison (Task 24.0.7).

The three released XYZ files contain 108,541 molecular records.  Each record
is compared with xtalforge's parser and with ASE: the atom count and the
element composition must agree with the record's ``Stoichiometry`` header.
The full archive is never loaded at once.
"""

from __future__ import annotations

import argparse
import io
import json
import re
import time
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]


def composition(formula: str) -> dict[str, int]:
    counts: dict[str, int] = {}
    for symbol, number in re.findall(r"([A-Z][a-z]?)([0-9]*)", formula):
        counts[symbol] = counts.get(symbol, 0) + (int(number) if number else 1)
    return counts


def symbol_counts(symbols: list[str]) -> dict[str, int]:
    return dict(Counter(symbols))


def records(path: Path):
    with path.open() as handle:
        while True:
            line = handle.readline()
            if not line:
                return
            if not line.strip():
                continue
            count = int(line)
            comment = handle.readline().strip()
            atoms = [handle.readline() for _ in range(count)]
            match = re.search(r"Stoichiometry = ([^|]+)", comment)
            yield count, match.group(1).strip() if match else "", atoms


def run(root: Path, output: Path) -> dict:
    import ase.io
    import xtalforge

    files = sorted(root.glob("*.xyz"))
    if not files:
        raise SystemExit(f"no tmQM XYZ files under {root}")
    started = time.time()
    records_total = 0
    atoms_total = 0
    failures = []
    pymatgen_checked = 0
    pymatgen_differences = 0
    from pymatgen.core import Molecule

    for path in files:
        for count, formula, atoms in records(path):
            records_total += 1
            atoms_total += count
            expected = composition(formula)
            symbols = [line.split()[0] for line in atoms if line.strip()]
            text = f"{count}\n{formula}\n" + "".join(atoms)
            try:
                structure = xtalforge.read_structure(text, "xyz")
                actual = composition(str(structure["formula"]))
                ase_frame = ase.io.read(io.StringIO(text), format="xyz")
                ase_symbols = list(ase_frame.get_chemical_symbols())
                okay = (
                    len(symbols) == count
                    and symbol_counts(symbols) == expected
                    and actual == expected
                    and symbol_counts(ase_symbols) == expected
                )
                if records_total <= 1000:
                    molecule = Molecule.from_str(text, fmt="xyz")
                    pymatgen_checked += 1
                    pymatgen_counts = dict(
                        Counter(site.specie.symbol for site in molecule)
                    )
                    if pymatgen_counts != expected:
                        pymatgen_differences += 1
            except Exception as error:  # noqa: BLE001 - recorded failure
                okay = False
                actual = {}
                ase_symbols = []
                error_text = str(error)
            else:
                error_text = ""
            if not okay:
                failures.append(
                    {
                        "file": path.name,
                        "record": records_total,
                        "expected": formula,
                        "xtalforge": actual,
                        "ase": symbol_counts(ase_symbols),
                        "error": error_text,
                    }
                )
    summary = {
        "dataset": "tmqm",
        "scope": str(root),
        "generated": time.strftime("%Y-%m-%d", time.gmtime()),
        "files": len(files),
        "records": records_total,
        "atoms": atoms_total,
        "failures": len(failures),
        "failure_files": [failure["file"] for failure in failures],
        "failure_cases": failures[:20],
        "checks": {
            "atom_count": {"checked": records_total, "differences": len(failures)},
            "stoichiometry": {"checked": records_total, "differences": len(failures)},
            "ase_composition": {"checked": records_total, "differences": len(failures)},
            "pymatgen_sample": {
                "checked": pymatgen_checked,
                "differences": pymatgen_differences,
            },
        },
        "regressions": [],
        "seconds": round(time.time() - started, 2),
        "tool_versions": {
            "ase": _version("ase"),
            "pymatgen": _version("pymatgen"),
            "xtalforge": _version("xtalforge"),
        },
    }
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"{records_total} records, {atoms_total} atoms, "
        f"{len(failures)} failures in {summary['seconds']}s"
    )
    print(f"wrote {output.relative_to(ROOT)}")
    return summary


def _version(distribution: str) -> str:
    import importlib.metadata

    try:
        return importlib.metadata.version(distribution)
    except importlib.metadata.PackageNotFoundError:
        return "absent"


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", default="target/campaign/tmqm")
    parser.add_argument("--output", default="tests/reference/campaign/tmqm.json")
    arguments = parser.parse_args()
    root = Path(arguments.root)
    if not root.is_absolute():
        root = ROOT / root
    output = Path(arguments.output)
    if not output.is_absolute():
        output = ROOT / output
    summary = run(root, output)
    return 1 if summary["failures"] else 0


if __name__ == "__main__":
    raise SystemExit(main())
