"""Writes ``tests/reference/matrix.json`` and the rendered validation matrix.

Run after adding a surface export or a parity row:

    python scripts/reference/matrix/build.py

The per-subtask defaults below are the planned oracle, material set, metric
and tolerance of Phase 24; a `done` override replaces them with the values the
test actually enforces, and its `test` file must exist.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import inventory  # noqa: E402

ROOT = inventory.ROOT
MATRIX = ROOT / "tests" / "reference" / "matrix.json"
OVERRIDES = ROOT / "tests" / "reference" / "matrix-overrides.json"
RENDERED = ROOT / "docs" / "guide" / "validation-matrix.md"

# subtask prefix -> (oracle, reference, material set, metric, tolerance, unit, tier)
DOMAINS = {
    "24.1": (["L0", "L3"], "COD and NIST certificates", "catalogue", "cell and provenance", 1e-6, "relative", "ci"),
    "24.2": (["L0", "L1", "L2"], "gemmi, ASE, pymatgen", "catalogue and variants", "max deviation", 1e-6, "relative", "ci"),
    "24.3": (["L0", "L2"], "spglib, cctbx", "catalogue, 530 Hall settings", "exact dataset and positions", 1e-6, "relative", "ci"),
    "24.4": (["L0", "L2"], "pymatgen, Voro++, RDKit", "catalogue", "max deviation", 1e-6, "relative", "ci"),
    "24.5": (["L0", "L1", "L2", "L3"], "pymatgen XRD, GSAS-II, NIST SRM", "catalogue", "max 2theta error", 1e-4, "degrees", "ci"),
    "24.6": (["L0", "L2"], "pymatgen, enumlib, icet", "metals, alloys, catalogue", "exact counts and positions", 1e-6, "relative", "full"),
    "24.7": (["L0", "L1", "L2"], "RDKit, LAMMPS, ASE", "molecules, MOFs, LJ clusters", "max energy/force error", 1e-5, "relative", "full"),
    "24.8": (["L0", "L2", "L3"], "mofchecker, MOFid, PORMAKE, CrystalNets", "CoRE MOF 2019", "agreement fraction", 0.01, "fraction", "full"),
    "24.9": (["L0", "L1", "L2", "L3"], "Zeo++, RASPA, NIST ISODB", "CoRE MOF 2019", "max deviation", 0.05, "angstrom", "full"),
    "24.10": (["L0", "L1", "L2", "L3"], "GSAS-II, pymatgen, phonopy", "catalogue", "max intensity error", 1e-3, "relative", "full"),
    "24.11": (["L0", "L2"], "RDKit, ASE, pyxtal", "reference molecules and cells", "max deviation", 1e-6, "relative", "ci"),
    "24.12": (["L0", "L2"], "pymatgen, ASE", "engine fixtures", "exact parsed values", 1e-6, "relative", "full"),
    "24.13": (["L0", "L2"], "DScribe, onnxruntime, pyarrow", "catalogue and CoRE subset", "max descriptor error", 5e-4, "relative", "ci"),
    "24.14": (["L0"], "cross-surface and proptest", "reference cases", "exact or 1e-9", 1e-9, "relative", "ci"),
    "24.15": (["L0"], "validation report", "all rows", "gate", 1.0, "fraction", "ci"),
}
DEFAULT = (["L0"], "internal invariants", "reference cases", "max deviation", 1e-6, "relative", "ci")


def metadata_for(subtask: str) -> dict:
    parts = subtask.split(".")
    prefix = ".".join(parts[:2]) if len(parts) >= 2 else ""
    oracle, reference, material, metric, tolerance, unit, tier = DOMAINS.get(prefix, DEFAULT)
    return {
        "oracle": list(oracle),
        "reference": reference,
        "material_set": material,
        "metric": metric,
        "tolerance": tolerance,
        "unit": unit,
        "tier": tier,
    }


def normalise(symbol: str) -> list[str]:
    candidates = [symbol]
    for suffix in ("_info", "_text", "_arrays", "_numpy"):
        if symbol.endswith(suffix):
            candidates.append(symbol[: -len(suffix)])
    for prefix in ("ff_", "mof_", "build_", "ml_", "engine_", "plot_"):
        if symbol.startswith(prefix):
            candidates.append(symbol[len(prefix) :])
    return candidates


def resolve(symbol: str, appendix: dict[str, str]) -> str:
    candidates = normalise(symbol)
    kebab = symbol.replace("-", "_")
    candidates.append(kebab)
    candidates.append(symbol.split()[-1].replace("-", "_"))
    for candidate in candidates:
        if candidate in appendix:
            return appendix[candidate]
    # Every remaining export is still part of the cross-surface matrix row,
    # which Task 24.14.1 validates one reference case per row.
    return "24.14.1"


def overrides() -> dict[str, dict]:
    if not OVERRIDES.is_file():
        return {}
    return json.loads(OVERRIDES.read_text()).get("capabilities", {})


def build() -> dict:
    appendix = inventory.appendix_map()
    override = overrides()
    keys = sorted(inventory.inventory())
    unknown = sorted(set(override) - set(keys))
    if unknown:
        raise SystemExit(f"overrides name unknown capabilities: {unknown}")
    rows = []
    for key in keys:
        surface, symbol = key.split(":", 1)
        subtask = resolve(symbol, appendix)
        row = {
            "capability": key,
            "surface": surface,
            "symbol": symbol,
            "subtask": subtask,
            "status": "todo",
            "test": "",
            **metadata_for(subtask),
        }
        if key in override:
            row.update(override[key])
        rows.append(row)
    return {
        "generated_by": "scripts/reference/matrix/build.py",
        "source": "CLI --help, Python stubs, WASM exports, docs/api/parity.md",
        "capabilities": rows,
    }


def render(document: dict) -> str:
    rows = document["capabilities"]
    done = sum(1 for row in rows if row["status"] == "done")
    lines = [
        "# Validation matrix",
        "",
        "Generated by `scripts/reference/matrix/build.py` from the real surface",
        "exports (CLI `--help`, Python stubs, WASM exports and",
        "`docs/api/parity.md`). Do not edit by hand; `scripts/check-validation-matrix.sh`",
        "fails when this page, the JSON matrix and the exports disagree.",
        "",
        f"- Capabilities: {len(rows)}",
        f"- Validated (`done`): {done}",
        f"- Pending (`todo`): {len(rows) - done}",
        "",
        "| Capability | Surface | Subtask | Oracle | Reference | Tolerance | Tier | Status |",
        "|---|---|---|---|---|---|---|---|",
    ]
    for row in rows:
        lines.append(
            "| `{capability}` | {surface} | {subtask} | {oracle} | {reference} | "
            "{tolerance:g} {unit} | {tier} | {status} |".format(
                capability=row["capability"],
                surface=row["surface"],
                subtask=row["subtask"],
                oracle=", ".join(row["oracle"]),
                reference=row["reference"],
                tolerance=row["tolerance"],
                unit=row["unit"],
                tier=row["tier"],
                status=row["status"],
            )
        )
    return "\n".join(lines) + "\n"


def main() -> int:
    document = build()
    MATRIX.parent.mkdir(parents=True, exist_ok=True)
    MATRIX.write_text(json.dumps(document, indent=2) + "\n")
    RENDERED.write_text(render(document))
    print(f"wrote {MATRIX.relative_to(ROOT)} ({len(document['capabilities'])} rows)")
    print(f"wrote {RENDERED.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
