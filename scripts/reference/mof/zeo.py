"""Zeo++ pore reference (Task 24.9.1).

Runs `network -res`, `-sa 1.2 1.2 10000`, `-vol 1.2 1.2 100000`,
`-volpo 1.2 1.2 100000` and `-chan 1.2` from Zeo++ 0.3 on the prepared MOFs
and records D_i (LCD), D_f (PLD), D_if, Monte-Carlo ASA, AV and POAV and the
maximum channel dimensionality. Set ZEO_BIN to the `network` binary.
"""

from __future__ import annotations

import argparse
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

FILES = [
    common.ROOT / "tests" / "corpus" / "prepared" / name
    for name in (
        "HKUST-1.cif",
        "MOF-5.cif",
        "ZIF-8.cif",
        "MOF-74.cif",
        "UiO-66.cif",
        "pocket-shell.cif",
    )
]
PROBE = "1.2"
SURFACE_SAMPLES = "10000"
VOLUME_SAMPLES = "100000"


def binary() -> Path:
    candidate = os.environ.get("ZEO_BIN") or shutil.which("network")
    if not candidate:
        raise SystemExit("ZEO_BIN is not set and `network` is not in PATH")
    return Path(candidate)


def field(text: str, label: str) -> float:
    match = re.search(rf"{re.escape(label)}:\s*([-+0-9.eE]+)", text)
    if not match:
        raise SystemExit(f"missing {label!r} in Zeo++ output:\n{text}")
    return float(match.group(1))


def run(path: Path) -> dict:
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        target = work / path.name
        target.write_bytes(path.read_bytes())

        def command(arguments: list[str]) -> None:
            subprocess.run(
                [str(binary()), *arguments, target.name],
                cwd=work,
                check=True,
                capture_output=True,
                text=True,
                timeout=600,
            )

        command(["-res"])
        values = (work / (path.stem + ".res")).read_text().split()
        numbers = []
        for value in values:
            try:
                numbers.append(float(value))
            except ValueError:
                continue
        # The .res line is: file D_i D_f D_if
        if len(numbers) < 3:
            raise SystemExit(f"unexpected Zeo++ result for {path.name}: {values}")
        di, df, dif = numbers[-3:]
        command(["-sa", PROBE, PROBE, SURFACE_SAMPLES])
        asa = field((work / (path.stem + ".sa")).read_text(), "ASA_A^2")
        command(["-vol", PROBE, PROBE, VOLUME_SAMPLES])
        av = field((work / (path.stem + ".vol")).read_text(), "AV_A^3")
        command(["-volpo", PROBE, PROBE, VOLUME_SAMPLES])
        poav = field((work / (path.stem + ".volpo")).read_text(), "POAV_A^3")
        command(["-chan", PROBE])
        chan_text = (work / (path.stem + ".chan")).read_text()
        dimensions = [int(value) for value in re.findall(r"dimensionality\s+(\d+)", chan_text)]
        channel_dimension = max(dimensions) if dimensions else 0
        return {
            "di": di,
            "df": df,
            "dif": dif,
            "asa_a2": asa,
            "av_a3": av,
            "poav_a3": poav,
            "channel_dimension": channel_dimension,
        }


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
        tolerances={
            "di_A": 0.05,
            "df_A": 0.05,
            "dif_A": 0.05,
            "mc_relative": 0.02,
        },
        cases=cases,
    )
    return common.finish("mof", "zeo_pores", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
