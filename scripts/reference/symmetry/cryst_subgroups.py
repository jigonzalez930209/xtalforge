"""GAP/Cryst subgroup invariants (Task 24.3.4).

GAP and the GPL-licensed Cryst package are not a build or runtime dependency:
this generator is an optional reference producer. It invokes a separately
installed ``gap`` executable, parses numeric invariants and stores the result
as a committed fixture. Consumers never run GAP.

Set ``GAP`` to the executable and ``GAP_ROOT`` to the GAP library directory
when the installation is not in the system prefix.
"""

from __future__ import annotations

import argparse
import os
import shutil
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

PROGRAM = """
if LoadPackage("Cryst") = fail then
    PrintTo("*errout*", "the GAP Cryst package is unavailable\\n");
    QUIT_GAP(1);
fi;
Print("MOYO_CRYST|version|", GAPInfo.Version, "|", InstalledPackageVersion("Cryst"), "\\n");
for number in [1..230] do
    space_group := SpaceGroupIT(3, number);
    classes := MaximalSubgroupClassReps(space_group, rec(latticeequal := true));
    indices := List(classes, IndexInParent);
    Sort(indices);
    Print("MOYO_CRYST|t|", number, "|", Length(indices));
    for index in indices do
        Print("|", index);
    od;
    Print("\\n");
od;
for number in [1..230] do
    space_group := SpaceGroupIT(3, number);
    for prime in [2,3] do
        classes := MaximalSubgroupClassReps(space_group, rec(classequal := true, primes := [prime]));
        count := Length(Filtered(classes, subgroup -> IndexInParent(subgroup) = prime));
        Print("MOYO_CRYST|k|", number, "|", prime, "|", count, "\\n");
    od;
od;
QUIT_GAP(0);
"""


def run_gap() -> tuple[dict[str, str], dict[int, list[int]], dict[int, dict[str, int]]]:
    executable = os.environ.get("GAP") or shutil.which("gap")
    if not executable:
        raise SystemExit(
            "GAP is not installed; set GAP to the executable to regenerate this fixture"
        )
    command = [executable, "-q"]
    root = os.environ.get("GAP_ROOT")
    if root:
        command.extend(["-l", root])
    environment = os.environ.copy()
    library = os.environ.get("GAP_LD_LIBRARY_PATH")
    if library:
        environment["LD_LIBRARY_PATH"] = library + ":" + environment.get(
            "LD_LIBRARY_PATH", ""
        )
    completed = subprocess.run(
        command,
        input=PROGRAM,
        text=True,
        capture_output=True,
        check=False,
        env=environment,
    )
    if completed.returncode != 0:
        raise SystemExit(f"GAP/Cryst failed:\n{completed.stderr}")
    versions: dict[str, str] = {}
    translation: dict[int, list[int]] = {}
    klassengleiche: dict[int, dict[str, int]] = {}
    for line in completed.stdout.splitlines():
        fields = line.strip().split("|")
        if not fields or fields[0] != "MOYO_CRYST":
            continue
        if fields[1] == "version":
            versions = {"gap": fields[2], "cryst": fields[3]}
        elif fields[1] == "t":
            number = int(fields[2])
            translation[number] = [int(value) for value in fields[4:]]
        elif fields[1] == "k":
            number = int(fields[2])
            klassengleiche.setdefault(number, {})[fields[3]] = int(fields[4])
    if not versions or len(translation) != 230 or len(klassengleiche) != 230:
        raise SystemExit("GAP/Cryst produced incomplete output")
    return versions, translation, klassengleiche


def build(
    translation: dict[int, list[int]], klassengleiche: dict[int, dict[str, int]]
) -> list[dict]:
    return [
        {
            "number": number,
            "maximal_translationengleiche_indices": translation[number],
            "maximal_klassengleiche_counts": klassengleiche[number],
        }
        for number in range(1, 231)
    ]


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    versions, translation, klassengleiche = run_gap()
    document = common.envelope(
        generator="scripts/reference/symmetry/cryst_subgroups.py",
        command="python scripts/reference/symmetry/cryst_subgroups.py",
        inputs=[],
        tool_versions=versions,
        tolerances={"index_exact": 0.5},
        cases=build(translation, klassengleiche),
    )
    return common.finish("symmetry", "cryst_subgroups", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
