"""CoRE MOF 2019 open-metal-site reference values (Task 24.8.3).

The default mode records the 18 committed CoRE MOF 2019 subset frameworks with
the published ``Has_OMS`` / ``Open_Metal_Sites`` columns and mofchecker 0.9.6's
``no_oms`` check.  Every difference between mofchecker and the CoRE columns is
listed so the Rust validation test can check that none is omitted.

``--campaign`` recomputes the same comparison over the complete 19,081-file
CoRE MOF 2019 public v2 archive downloaded into ``target/campaign/core_mof``
using the Python binding, and records the confusion matrix and every
disagreement in ``tests/reference/campaign/core_mof_oms.json``.

Run in the reference environment (mofchecker 0.9.6, pymatgen 2026.10.24)::

    python scripts/reference/mof/open_metal_sites.py [--check]
    python scripts/reference/mof/open_metal_sites.py --campaign [--check]
"""

from __future__ import annotations

import argparse
import csv
import sys
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

CORE_DIR = common.ROOT / "tests" / "external" / "core_mof"
SUBSET_CSV = common.REFERENCE / "mof" / "core_mof_oms_subset.csv"
CAMPAIGN_ROOT = common.ROOT / "target" / "campaign" / "core_mof"
ARCHIVE_DIR = CAMPAIGN_ROOT / "CoREMOF2019_public_v2_20241118"
TABLES = ("ASR_20241119.csv", "FSR_20241119.csv")


def _split_elements(text: str) -> list[str]:
    return sorted({item.strip() for item in text.split(",") if item.strip()})


def _install_mofchecker_compatibility() -> None:
    """mofchecker 0.9.6 predates two pymatgen 2026 API changes."""
    from pymatgen.analysis.graphs import StructureGraph
    from pymatgen.core.periodic_table import Element

    rare_earth = {
        "Sc",
        "Y",
        "La",
        "Ce",
        "Pr",
        "Nd",
        "Pm",
        "Sm",
        "Eu",
        "Gd",
        "Tb",
        "Dy",
        "Ho",
        "Er",
        "Tm",
        "Yb",
        "Lu",
    }
    if not hasattr(Element, "is_rare_earth_metal"):
        Element.is_rare_earth_metal = property(lambda self: str(self) in rare_earth)
    if not hasattr(StructureGraph, "with_local_env_strategy"):

        def with_local_env_strategy(cls, structure, strategy, *args, **kwargs):
            return cls.from_local_env_strategy(structure, strategy)

        StructureGraph.with_local_env_strategy = classmethod(with_local_env_strategy)


def _mofchecker_case(path: Path) -> dict:
    _install_mofchecker_compatibility()
    from mofchecker import MOFChecker
    from pymatgen.core import Structure

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        checker = MOFChecker(Structure.from_file(str(path)))
    _ok, indices = checker.checks["no_oms"].is_ok_and_indices
    elements = sorted({str(checker.structure[index].specie) for index in indices})
    has_oms = bool(indices)
    if has_oms != bool(checker.has_oms):
        raise SystemExit(f"{path.name}: mofchecker has_oms disagrees with flagged indices")
    return {
        "has_oms": has_oms,
        "open_metal_sites": elements,
        "open_site_count": len(indices),
    }


def _subset_cases() -> tuple[list[dict], list[dict]]:
    cases = []
    disagreements = []
    with SUBSET_CSV.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    for row in sorted(rows, key=lambda item: item["file"]):
        name = row["file"].strip()
        path = CORE_DIR / name
        expected_has = row["has_oms"].strip() == "Yes"
        expected_elements = _split_elements(row["open_metal_sites"])
        mofchecker = _mofchecker_case(path)
        case = {
            "file": path.relative_to(common.ROOT).as_posix(),
            "core_has_oms": expected_has,
            "core_open_metal_sites": expected_elements,
            "mofchecker_has_oms": mofchecker["has_oms"],
            "mofchecker_open_metal_sites": mofchecker["open_metal_sites"],
            "mofchecker_open_site_count": mofchecker["open_site_count"],
        }
        cases.append(case)
        if (
            expected_has != mofchecker["has_oms"]
            or expected_elements != mofchecker["open_metal_sites"]
        ):
            disagreements.append(
                {
                    "file": name,
                    "core_has_oms": expected_has,
                    "core_open_metal_sites": expected_elements,
                    "mofchecker_has_oms": mofchecker["has_oms"],
                    "mofchecker_open_metal_sites": mofchecker["open_metal_sites"],
                    "presence_differs": expected_has != mofchecker["has_oms"],
                    "elements_differ": expected_elements
                    != mofchecker["open_metal_sites"],
                }
            )
    return cases, disagreements


def subset(arguments) -> int:
    cases, disagreements = _subset_cases()
    inputs = [CORE_DIR / row["file"] for row in sorted(
        csv.DictReader(SUBSET_CSV.open(newline="", encoding="utf-8")),
        key=lambda item: item["file"],
    )]
    inputs.append(SUBSET_CSV)
    document = common.envelope(
        generator="scripts/reference/mof/open_metal_sites.py",
        command="python scripts/reference/mof/open_metal_sites.py",
        inputs=inputs,
        tool_versions={
            **common.versions(
                "xtalforge",
                "pymatgen",
                "mofchecker",
                "structuregraph-helpers",
            ),
            "open-metal-detector": "2018.12.3",
        },
        tolerances={"disagreement_fraction": 0.01},
        cases=cases,
    )
    document["core_mof_tables"] = {
        "dataset": "CoRE MOF 2019 public v2 (Zenodo 14184621, CC BY 4.0)",
        "table": "ASR_20241119.csv",
        "columns": ["Has_OMS", "Open_Metal_Sites"],
        "extract": SUBSET_CSV.relative_to(common.ROOT).as_posix(),
        "citation": (
            "Chung et al., J. Chem. Eng. Data 2019, 64, 5985-5998, "
            "https://doi.org/10.1021/acs.jced.9b00835"
        ),
    }
    document["mofchecker_definition"] = (
        "mofchecker 0.9.6 checks a symmetry-reduced primitive cell with a "
        "VESTA-cutoff graph; CN<=3 is open, CN4-8 use pymatgen "
        "LocalStructOrderParams with the OP_DEF weights and 0.5 threshold, "
        "and CN>8 is unresolved. The CoRE columns use the open_metal_detector "
        "Cordero-radius plane criterion on the P1 cell."
    )
    document["mofchecker_disagreements"] = disagreements
    return common.finish("mof", "open_metal_sites", document, check=arguments.check)


def _campaign_rows() -> list[tuple[str, Path, bool, list[str]]]:
    files: dict[tuple[str, str], Path] = {}
    for path in sorted(ARCHIVE_DIR.rglob("*.cif")):
        relative = path.relative_to(ARCHIVE_DIR).parts
        segments = [part for part in relative if part in ("ASR", "FSR")]
        if len(segments) != 1:
            raise SystemExit(f"cannot classify archive path {path}")
        key = (segments[0], path.stem)
        if key in files:
            raise SystemExit(f"duplicate archive stem {key}: {files[key]} and {path}")
        files[key] = path
    rows = []
    seen: set[Path] = set()
    for table in TABLES:
        segment = table.split("_", 1)[0]
        with (CAMPAIGN_ROOT / "tables" / table).open(
            newline="", encoding="utf-8-sig"
        ) as handle:
            for row in csv.DictReader(handle):
                name = row["filename"].strip()
                if not name:
                    continue
                path = files.get((segment, name))
                if path is None and name.endswith("_pacman"):
                    path = files.get((segment, name[: -len("_pacman")]))
                if path is None:
                    raise SystemExit(f"{table}: no archive CIF for {name!r}")
                if path in seen:
                    raise SystemExit(f"duplicate table mapping for {path}")
                seen.add(path)
                expected_has = row["Has_OMS"].strip() == "Yes"
                expected_elements = _split_elements(row["Open_Metal_Sites"])
                rows.append((table, path, expected_has, expected_elements))
    if len(seen) != len(files):
        raise SystemExit(f"tables cover {len(seen)} of {len(files)} archive CIFs")
    return rows


def campaign(arguments) -> int:
    import xtalforge

    rows = _campaign_rows()
    true_positive = true_negative = false_positive = false_negative = 0
    exact_matches = 0
    disagreements = []
    errors = []
    for index, (table, path, expected_has, expected_elements) in enumerate(rows):
        relative = path.relative_to(ARCHIVE_DIR).as_posix()
        try:
            text = path.read_text(encoding="utf-8")
            sites = xtalforge.mof_open_metal_sites(
                text, format_hint="cif", criterion="core"
            )
        except Exception as error:  # noqa: BLE001 - recorded in the fixture
            errors.append(
                {
                    "file": relative,
                    "table": table,
                    "error": f"{type(error).__name__}: {error}",
                }
            )
            continue
        actual_elements = sorted({str(site["element"]) for site in sites})
        actual_has = bool(actual_elements)
        if expected_has and actual_has:
            true_positive += 1
        elif expected_has and not actual_has:
            false_negative += 1
        elif not expected_has and actual_has:
            false_positive += 1
        else:
            true_negative += 1
        if actual_elements == expected_elements:
            exact_matches += 1
        if expected_has != actual_has or actual_elements != expected_elements:
            disagreements.append(
                {
                    "file": relative,
                    "table": table,
                    "expected_has_oms": expected_has,
                    "expected_open_metal_sites": expected_elements,
                    "actual_has_oms": actual_has,
                    "actual_open_metal_sites": actual_elements,
                    "presence_differs": expected_has != actual_has,
                    "elements_differ": expected_elements != actual_elements,
                }
            )
        if not arguments.check and (index + 1) % 2000 == 0:
            print(f"compared {index + 1}/{len(rows)}", flush=True)
    files = len(rows)
    compared = files - len(errors)
    presence_agreement = (true_positive + true_negative) / compared if compared else 0.0
    exact_agreement = exact_matches / compared if compared else 0.0
    document = {
        "dataset": "core_mof_oms",
        "scope": str(ARCHIVE_DIR.relative_to(common.ROOT)),
        "generated": common.reference_date(),
        "machine": common.machine_label(),
        "criterion": "core",
        "files": files,
        "compared": compared,
        "errors": len(errors),
        "error_cases": errors,
        "presence": {
            "true_positive": true_positive,
            "true_negative": true_negative,
            "false_positive": false_positive,
            "false_negative": false_negative,
            "agreement": presence_agreement,
        },
        "elements": {
            "exact_matches": exact_matches,
            "exact_agreement": exact_agreement,
        },
        "disagreement_count": len(disagreements),
        "disagreements": disagreements,
        "tolerance": 0.01,
        "tool_versions": {
            **common.versions("xtalforge", "mofchecker"),
            "open-metal-detector": "2018.12.3",
        },
        "tables": {
            table: common.sha256_file(CAMPAIGN_ROOT / "tables" / table)
            for table in TABLES
        },
        "archive": {
            "dataset": "CoRE MOF 2019 public v2 (Zenodo 14184621)",
            "license": "CC BY 4.0",
            "doi": "10.5281/zenodo.14184621",
        },
    }
    path = common.REFERENCE / "campaign" / "core_mof_oms.json"
    text = common.serialise(document)
    if arguments.check:
        if not path.is_file() or path.read_text() != text:
            print(f"reference drift: {path.relative_to(common.ROOT)}", file=sys.stderr)
            return 1
        print(f"ok {path.relative_to(common.ROOT)}")
        return 0
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    print(
        f"wrote {path.relative_to(common.ROOT)} "
        f"({len(disagreements)} disagreements)"
    )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    parser.add_argument(
        "--campaign",
        action="store_true",
        help="compare the full downloaded CoRE MOF 2019 archive",
    )
    arguments = parser.parse_args()
    return campaign(arguments) if arguments.campaign else subset(arguments)


if __name__ == "__main__":
    raise SystemExit(main())
