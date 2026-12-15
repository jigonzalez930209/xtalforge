"""Engine job scripts and failure outputs against shellcheck (Task 24.12.3)."""

from __future__ import annotations

import argparse
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {"exit_code": 0.0}
FAILURES = [
    ("scf_not_converged", "scf_not_converged.out", "scf_not_converged"),
    ("zbrent", "zbrent.out", "zbrent"),
    ("walltime_exceeded", "walltime_exceeded.out", "walltime_exceeded"),
    ("out_of_memory", "out_of_memory.out", "out_of_memory"),
    ("missing_pseudopotential", "missing_pseudopotential.out", "missing_pseudopotential"),
    ("normal", "normal.out", None),
]
SCRIPTS = [
    (
        "slurm-vasp-band",
        "slurm",
        "cd work/mof5-band && mpirun -np 4 vasp_std",
        "gpu",
        2,
        "02:30:00",
    ),
    (
        "pbs-vasp-relax",
        "pbs",
        "cd work/mof5-relax && mpirun -np 8 vasp_std",
        "workq",
        1,
        "24:00:00",
    ),
]


def shellcheck_path():
    candidate = Path(sys.executable).with_name("shellcheck")
    if candidate.is_file():
        return candidate
    found = shutil.which("shellcheck")
    if found is None:
        raise SystemExit("shellcheck is required to generate the engine job fixture")
    return Path(found)


def check_script(script, shellcheck):
    with tempfile.TemporaryDirectory() as directory:
        path = Path(directory) / "job.sh"
        path.write_text(script)
        checked = subprocess.run(
            [str(shellcheck), "-s", "bash", str(path)],
            capture_output=True,
            text=True,
            check=False,
        )
        syntax = subprocess.run(
            ["bash", "-n", str(path)],
            capture_output=True,
            text=True,
            check=False,
        )
    output = (checked.stdout + checked.stderr).strip()
    if checked.returncode != 0 or output:
        raise SystemExit(f"shellcheck failed: {output}")
    if syntax.returncode != 0:
        raise SystemExit(f"bash -n failed: {syntax.stderr.strip()}")
    return {
        "shellcheck_exit": checked.returncode,
        "shellcheck_output": output,
        "bash_syntax_exit": syntax.returncode,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    import xtalforge

    shellcheck = shellcheck_path()
    version_result = subprocess.run(
        [str(shellcheck), "--version"], capture_output=True, text=True, check=True
    )
    shellcheck_version = version_result.stdout.splitlines()[1].split(":", 1)[1].strip()
    cases = []
    for name, scheduler, command, queue, nodes, walltime in SCRIPTS:
        script = xtalforge.engine_script(scheduler, command, queue, nodes, walltime)
        checks = check_script(script, shellcheck)
        cases.append(
            {
                "kind": "script",
                "name": name,
                "scheduler": scheduler,
                "command": command,
                "queue": queue,
                "nodes": nodes,
                "walltime": walltime,
                "script": script,
                "shellcheck_version": shellcheck_version,
                **checks,
            }
        )
    base = Path("crates/xtalforge-engines/tests/fixtures/engines/failures")
    inputs = []
    for name, filename, expected in FAILURES:
        path = base / filename
        inputs.append(path)
        text = (common.ROOT / path).read_text()
        cases.append(
            {
                "kind": "failure",
                "name": name,
                "input": path.as_posix(),
                "text": text,
                "expected_code": expected,
            }
        )
    tool_versions = common.versions("shellcheck-py", "xtalforge")
    tool_versions["shellcheck"] = shellcheck_version
    document = common.envelope(
        generator="scripts/reference/materials/engine_jobs.py",
        command="python scripts/reference/materials/engine_jobs.py",
        inputs=inputs,
        tool_versions=tool_versions,
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "engine_jobs", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
