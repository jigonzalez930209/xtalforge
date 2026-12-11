"""Zeo++ pore reference (Task 24.9.1).

Runs `network -res` from Zeo++ 0.3 on the prepared MOFs and records the
D_i (LCD), D_f (PLD) and D_if values. Set ZEO_BIN to the `network` binary.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = [
    common.ROOT / "tests" / "corpus" / "prepared" / name
    for name in ("HKUST-1.cif", "MOF-5.cif", "ZIF-8.cif", "MOF-74.cif", "UiO-66.cif")
]


def binary() -> Path:
    candidate = os.environ.get("ZEO_BIN") or shutil.which("network")
    if not candidate:
        raise SystemExit("ZEO_BIN is not set and `network` is not in PATH")
    return Path(candidate)


def run(path: Path) -> dict:
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        target = work / path.name
        target.write_bytes(path.read_bytes())
        subprocess.run(
            [str(binary()), "-res", target.name],
            cwd=work,
            check=True,
            capture_output=True,
            text=True,
            timeout=300,
        )
        result = work / (path.stem + ".res")
        values = result.read_text().split()
        numbers = []
        for value in values:
            try:
                numbers.append(float(value))
            except ValueError:
                continue
        # The .res line is: file D_i D_f D_if
        if len(numbers) < 3:
            raise SystemExit(f"unexpected Zeo++ result for {path.name}: {values}")
        return {"di": numbers[-3], "df": numbers[-2], "dif": numbers[-1]}


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases = []
    for path in FILES:
        values = run(path)
        cases.append({"file": path.relative_to(common.ROOT).as_posix(), **values})
    document = common.envelope(
        generator="scripts/reference/mof/zeo.py",
        command="ZEO_BIN=... python scripts/reference/mof/zeo.py",
        inputs=FILES,
        tool_versions={"zeo++": "0.3"},
        tolerances={"di_A": 0.05, "df_A": 0.05, "dif_A": 0.05},
        cases=cases,
    )
    return common.finish("mof", "zeo_pores", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
