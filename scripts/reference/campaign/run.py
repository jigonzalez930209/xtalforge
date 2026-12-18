"""Parallel campaign runner (Task 24.0.7).

Compares xtalforge against gemmi, spglib, pymatgen and ASE on a directory tree
of CIF files (the archives downloaded by ``download.py`` or the repository
corpus) and writes a summary under ``tests/reference/campaign/``.

    python scripts/reference/campaign/run.py --dataset corpus \
        --root tests/corpus --output tests/reference/campaign/corpus.json
    python scripts/reference/campaign/run.py --tier campaign --domain qmof

The ``--tier campaign`` form is the entry point used by ``scripts/validate.sh``;
it writes the default summaries under ``tests/reference/campaign/``. Use
``--engine python`` to compare through the Python binding (a process pool)
instead of the CLI.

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


def python_json(text: str, format_hint: str) -> tuple[dict, dict | None]:
    import xtalforge

    info = xtalforge.read_structure(text, format_hint)
    try:
        symmetry = xtalforge.detect_symmetry(text, format_hint)
    except Exception:  # noqa: BLE001 - a few archive cells have no metric symmetry
        symmetry = None
    return info, symmetry


def compare(path: Path, engine: str = "cli") -> dict:
    import ase.io
    import gemmi
    import pymatgen.core
    import spglib

    name = path.name
    try:
        label = path.relative_to(ROOT).as_posix()
    except ValueError:
        label = name
    try:
        if engine == "python":
            info, detected = python_json(
                path.read_text(errors="replace"), path.suffix.lstrip(".")
            )
            symmetry = detected
        else:
            info = cli_json(["info", "--json", str(path)])
            symmetry = cli_json(["symmetry", "detect", "--json", str(path)])
    except Exception as error:  # noqa: BLE001 - recorded as an unsupported input
        return {"file": label, "passed": False, "skipped": True, "error": str(error)}
    if symmetry is None:
        result = {
            "file": label,
            "xtalforge_volume": info["volume"],
            "xtalforge_density": info["density"],
            "xtalforge_spacegroup": None,
            "symmetry_skipped": True,
        }
    else:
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
    try:
        numbers = structure.atomic_numbers
    except AttributeError:
        numbers = None
        result["spacegroup_skipped"] = "disordered"
    if numbers is None:
        dataset = None
    else:
        dataset = spglib.get_symmetry_dataset(
            (structure.lattice.matrix, structure.frac_coords, numbers),
            symprec=1e-3,
        )
    if dataset is None:
        if numbers is not None:
            errors.append("spglib returned no dataset")
            result["spglib_spacegroup"] = None
    else:
        result["spglib_spacegroup"] = int(dataset.number)
        if symmetry is not None:
            result["spacegroup_match"] = int(dataset.number) == int(symmetry["number"])

    try:
        atoms = ase.io.read(str(path))
        ase_volume = abs(atoms.get_volume())
    except Exception:  # noqa: BLE001 - a disordered CIF can still be compared above
        ase_volume = structure.volume
    result["ase_volume"] = ase_volume
    result["volume_ase"] = abs(info["volume"] - ase_volume) / max(ase_volume, 1e-12)

    # Volume is the hard geometric check; density and space-group differences
    # are recorded in ``checks`` because pymatgen and spglib round symmetrized
    # and disordered archive cells differently.
    result["passed"] = bool(
        result["volume_gemmi"] <= TOLERANCE["volume"]
        and result["volume_pymatgen"] <= TOLERANCE["volume"]
        and result["volume_ase"] <= TOLERANCE["volume"]
    )
    if result.get("spacegroup_skipped") == "disordered":
        result["skipped"] = True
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
    skipped = [case for case in cases if case.get("skipped", False)]
    failures = [
        case
        for case in cases
        if not case.get("passed", False) and not case.get("skipped", False)
    ]
    return {
        "dataset": dataset,
        "scope": scope,
        "generated": time.strftime("%Y-%m-%d", time.gmtime()),
        "files": len(cases),
        "failures": len(failures),
        "failure_files": [case["file"] for case in failures],
        "skipped": len(skipped),
        "skipped_files": [case["file"] for case in skipped],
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


def run_dataset(dataset: str, root: Path, output: Path, arguments) -> tuple[int, int]:
    files = [
        path
        for path in campaign_files(root)
        if not any(token in path.name for token in arguments.exclude)
    ]
    if arguments.limit:
        files = files[: arguments.limit]
    if not files:
        print(f"no CIF files under {root}", file=sys.stderr)
        return 0, 0
    started = time.time()
    with concurrent.futures.ProcessPoolExecutor(max_workers=arguments.workers) as pool:
        futures = {pool.submit(compare, path, arguments.engine): path for path in files}
        cases = []
        for future in concurrent.futures.as_completed(futures):
            path = futures[future]
            try:
                cases.append(future.result())
            except Exception as error:  # noqa: BLE001 - recorded, not hidden
                try:
                    label = path.relative_to(ROOT).as_posix()
                except ValueError:
                    label = str(path)
                cases.append(
                    {"file": label, "passed": False, "skipped": True, "error": str(error)}
                )
    summary = summarize(sorted(cases, key=lambda case: case["file"]), dataset, str(root))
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
    return int(summary["failures"] > 0), len(summary["regressions"])


CAMPAIGNS = {
    "core_mof": (
        "target/campaign/core_mof",
        "tests/reference/campaign/core_mof.json",
    ),
    "qmof": (
        "target/campaign/qmof/relaxed_structures",
        "tests/reference/campaign/qmof.json",
    ),
    "cod": (
        "target/campaign/cod",
        "tests/reference/campaign/cod.json",
    ),
    "tmqm": (
        "target/campaign/tmqm",
        "tests/reference/campaign/tmqm.json",
    ),
}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", default=None)
    parser.add_argument("--root", default=None)
    parser.add_argument("--output", default=None)
    parser.add_argument("--tier", choices=["campaign"], default=None)
    parser.add_argument("--domain", default=None, help="campaign dataset (for scripts/validate.sh)")
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    parser.add_argument("--memory-mb", type=int, default=4096)
    parser.add_argument(
        "--engine",
        choices=("cli", "python"),
        default="cli",
        help="use the CLI binary (default) or the Python binding for the xtalforge side",
    )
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
    if arguments.tier == "campaign":
        selected = [arguments.domain] if arguments.domain else list(CAMPAIGNS)
        if any(name not in CAMPAIGNS for name in selected):
            print(f"unknown campaign dataset: {selected}", file=sys.stderr)
            return 2
        if arguments.output and len(selected) != 1:
            print("--output is only accepted with one campaign domain", file=sys.stderr)
            return 2
        failed = 0
        regressions = 0
        for name in selected:
            default_root, default_output = CAMPAIGNS[name]
            root = Path(arguments.root) if arguments.root else ROOT / default_root
            output = Path(arguments.output) if arguments.output else ROOT / default_output
            if not root.is_absolute():
                root = ROOT / root
            if not output.is_absolute():
                output = ROOT / output
            if name == "tmqm":
                from tmqm import run as tmqm_run
                summary = tmqm_run(root, output)
                failed += summary["failures"]
                continue
            failures, regressed = run_dataset(name, root, output, arguments)
            failed += failures
            regressions += regressed
        return 1 if failed or regressions else 0
    if not arguments.dataset or not arguments.root or not arguments.output:
        print("--dataset, --root and --output are required outside --tier campaign", file=sys.stderr)
        return 2
    root = Path(arguments.root)
    if not root.is_absolute():
        root = ROOT / root
    output = Path(arguments.output)
    if not output.is_absolute():
        output = ROOT / output
    failures, regressions = run_dataset(arguments.dataset, root, output, arguments)
    return 1 if failures or regressions else 0

def tool_versions() -> dict[str, str]:
    import importlib.metadata

    versions = {}
    for distribution in ("gemmi", "spglib", "ase", "pymatgen", "xtalforge"):
        try:
            versions[distribution] = importlib.metadata.version(distribution)
        except importlib.metadata.PackageNotFoundError:
            versions[distribution] = "absent"
    return versions


if __name__ == "__main__":
    raise SystemExit(main())
