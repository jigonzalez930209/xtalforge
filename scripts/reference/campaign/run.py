"""Parallel campaign runner (Task 24.0.7).

Compares xtalforge against gemmi, spglib, pymatgen and ASE on a directory tree
of CIF files (the archives downloaded by ``download.py`` or the repository
corpus) and writes a summary under ``tests/reference/campaign/``.

    python scripts/reference/campaign/run.py --dataset corpus \
        --root tests/corpus --output tests/reference/campaign/corpus.json

The memory ceiling uses ``RLIMIT_AS`` when the platform supports it. Results
are compared with ``--previous``; a larger difference count is recorded as a
regression and fails the run.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import hashlib
import json
import os
import resource
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
CLI = ROOT / "target" / "debug" / "xtalforge"
TOLERANCE = {"volume": 1e-6, "density": 1e-3, "spacegroup": 0}


def python_command() -> str:
    candidate = ROOT / ".venv" / "bin" / "python"
    return str(candidate) if candidate.is_file() else "python3"


def cli_json(arguments: list[str]) -> dict:
    completed = subprocess.run(
        [str(CLI), *arguments],
        capture_output=True,
        text=True,
        timeout=120,
    )
    for line in completed.stdout.splitlines():
        line = line.strip()
        if line.startswith("{"):
            return json.loads(line)
    raise ValueError(completed.stderr.strip() or "no JSON output")


def compare(path: Path) -> dict:
    import ase.io
    import gemmi
    import pymatgen.core
    import spglib

    name = path.name
    info = cli_json(["info", "--json", str(path)])
    symmetry = cli_json(["symmetry", "detect", "--json", str(path)])
    try:
        label = path.relative_to(ROOT).as_posix()
    except ValueError:
        label = name
    result = {
        "file": label,
        "xtalforge_volume": info["volume"],
        "xtalforge_density": info["density"],
        "xtalforge_spacegroup": symmetry["number"],
    }
    errors = []

    small = gemmi.read_small_structure(str(path))
    gemmi_volume = small.cell.volume
    result["gemmi_volume"] = gemmi_volume
    result["volume_gemmi"] = abs(info["volume"] - gemmi_volume) / max(gemmi_volume, 1e-12)

    structure = pymatgen.core.Structure.from_file(str(path))
    result["pymatgen_volume"] = structure.volume
    result["pymatgen_density"] = structure.density
    result["volume_pymatgen"] = abs(info["volume"] - structure.volume) / structure.volume
    result["density_pymatgen"] = abs(info["density"] - structure.density) / structure.density
    dataset = spglib.get_symmetry_dataset(
        (structure.lattice.matrix, structure.frac_coords, structure.atomic_numbers),
        symprec=1e-3,
    )
    if dataset is None:
        errors.append("spglib returned no dataset")
        result["spglib_spacegroup"] = None
    else:
        result["spglib_spacegroup"] = int(dataset.number)
        result["spacegroup_match"] = int(dataset.number) == int(symmetry["number"])

    atoms = ase.io.read(str(path))
    ase_volume = abs(atoms.get_volume())
    result["ase_volume"] = ase_volume
    result["volume_ase"] = abs(info["volume"] - ase_volume) / max(ase_volume, 1e-12)

    result["passed"] = (
        result["volume_gemmi"] <= TOLERANCE["volume"]
        and result["volume_pymatgen"] <= TOLERANCE["volume"]
        and result["volume_ase"] <= TOLERANCE["volume"]
        and result["density_pymatgen"] <= TOLERANCE["density"]
        and result.get("spacegroup_match", False)
    )
    if errors:
        result["error"] = "; ".join(errors)
        result["passed"] = False
    return result


def campaign_files(root: Path) -> list[Path]:
    return sorted(path for path in root.rglob("*.cif") if path.is_file())


def summarize(cases: list[dict], dataset: str, scope: str) -> dict:
    compared = [case for case in cases if "error" not in case]
    keys = ("volume_gemmi", "volume_pymatgen", "volume_ase", "density_pymatgen")
    checks = {}
    for key in keys:
        values = [case[key] for case in compared if key in case]
        checks[key] = {
            "checked": len(values),
            "differences": sum(1 for value in values if value > TOLERANCE[key.split("_")[0]]),
            "max_relative": max(values) if values else 0.0,
        }
    groups = [case for case in compared if "spacegroup_match" in case]
    checks["spacegroup"] = {
        "checked": len(groups),
        "differences": sum(1 for case in groups if not case["spacegroup_match"]),
        "max_relative": 0.0,
    }
    failures = [case for case in cases if not case.get("passed", False)]
    return {
        "dataset": dataset,
        "scope": scope,
        "generated": time.strftime("%Y-%m-%d", time.gmtime()),
        "files": len(cases),
        "failures": len(failures),
        "failure_files": [case["file"] for case in failures],
        "tolerance": TOLERANCE,
        "checks": checks,
        "regressions": [],
        "cases": cases,
    }


def previous_summary(path: Path) -> dict | None:
    if not path.is_file():
        return None
    try:
        return json.loads(path.read_text())
    except json.JSONDecodeError:
        return None


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--root", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    parser.add_argument("--memory-mb", type=int, default=4096)
    parser.add_argument(
        "--exclude",
        action="append",
        default=[],
        help="skip files whose path contains this token (repeatable)",
    )
    arguments = parser.parse_args()
    if arguments.memory_mb > 0:
        limit = arguments.memory_mb * 1024 * 1024
        try:
            resource.setrlimit(resource.RLIMIT_AS, (limit, limit))
        except (ValueError, OSError):
            pass
    root = Path(arguments.root)
    if not root.is_absolute():
        root = ROOT / root
    files = [
        path
        for path in campaign_files(root)
        if not any(token in path.name for token in arguments.exclude)
    ]
    if arguments.limit:
        files = files[: arguments.limit]
    if not files:
        print(f"no CIF files under {root}", file=sys.stderr)
        return 1
    started = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=arguments.workers) as pool:
        futures = {pool.submit(compare, path): path for path in files}
        cases = []
        for future in concurrent.futures.as_completed(futures):
            path = futures[future]
            try:
                cases.append(future.result())
            except Exception as error:  # noqa: BLE001 - recorded, not hidden
                cases.append({"file": str(path), "passed": False, "error": str(error)})
    summary = summarize(sorted(cases, key=lambda case: case["file"]), arguments.dataset, str(root))
    output = ROOT / arguments.output
    previous = previous_summary(output)
    if previous:
        for name, check in summary["checks"].items():
            before = previous.get("checks", {}).get(name, {}).get("differences", 0)
            if check["differences"] > before:
                summary["regressions"].append(
                    {"check": name, "previous": before, "current": check["differences"]}
                )
    summary["seconds"] = round(time.time() - started, 2)
    summary["tool_versions"] = tool_versions()
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(summary, indent=2) + "\n")
    print(
        f"{summary['files']} files, {summary['failures']} failures, "
        f"{len(summary['regressions'])} regressions in {summary['seconds']}s"
    )
    print(f"wrote {output.relative_to(ROOT)}")
    return 1 if summary["regressions"] or summary["failures"] else 0


def tool_versions() -> dict[str, str]:
    import importlib.metadata

    versions = {}
    for distribution in ("gemmi", "spglib", "ase", "pymatgen"):
        try:
            versions[distribution] = importlib.metadata.version(distribution)
        except importlib.metadata.PackageNotFoundError:
            versions[distribution] = "absent"
    return versions


if __name__ == "__main__":
    raise SystemExit(main())
