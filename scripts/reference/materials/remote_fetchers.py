"""Remote fetcher responses against catalogue structures (Task 24.12.5)."""

from __future__ import annotations

import argparse
import json
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

ROOT = common.ROOT
REMOTE = "crates/xtalforge/tests/fixtures/remote"
MATERIALS = "tests/materials/materials.json"
COD_BASE = "http://www.crystallography.net/cod/"
TOLERANCES = {"relative": 1e-6, "angstrom": 1e-6}


def structure_matcher():
    from pymatgen.analysis.structure_matcher import StructureMatcher

    return StructureMatcher(ltol=1e-6, stol=1e-6, angle_tol=1e-4)


def optimade_structure(text: str):
    from pymatgen.core import Structure

    document = json.loads(text)
    entry = document["data"][0]
    attributes = entry["attributes"]
    lattice = np.asarray(attributes["lattice_vectors"], dtype=float)
    positions = attributes["cartesian_site_positions"]
    species = attributes["species_at_sites"]
    return entry["id"], Structure(lattice, species, positions, coords_are_cartesian=True)


def mp_species(site):
    species = site["species"]
    if isinstance(species, str):
        return species
    if isinstance(species, dict):
        return species["element"]
    for item in species:
        if isinstance(item, str):
            return item
        if isinstance(item, dict) and "element" in item:
            return item["element"]
    raise ValueError("empty Materials Project species")


def materials_project_structure(text: str):
    from pymatgen.core import Lattice, Structure

    document = json.loads(text)
    entry = document["data"][0]
    block = entry["structure"]
    lattice_data = block["lattice"]
    if "matrix" in lattice_data:
        lattice = np.asarray(lattice_data["matrix"], dtype=float)
    else:
        lattice = Lattice.from_parameters(
            lattice_data["a"],
            lattice_data["b"],
            lattice_data["c"],
            lattice_data["alpha"],
            lattice_data["beta"],
            lattice_data["gamma"],
        ).matrix
    species = [mp_species(site) for site in block["sites"]]
    if all("xyz" in site for site in block["sites"]):
        positions = [site["xyz"] for site in block["sites"]]
        return entry["material_id"], Structure(
            lattice, species, positions, coords_are_cartesian=True
        )
    positions = [site["abc"] for site in block["sites"]]
    return entry["material_id"], Structure(lattice, species, positions)


def parsed_response(provider: str, text: str):
    from pymatgen.core import Structure

    if provider == "cod":
        structure = Structure.from_str(text, fmt="cif")
        return None, structure
    if provider == "optimade":
        return optimade_structure(text)
    if provider == "materials-project":
        return materials_project_structure(text)
    raise ValueError(provider)


def recorded_case(provider: str, identifier: str, response: str, catalogue: str):
    from pymatgen.core import Structure

    response_text = (ROOT / response).read_text()
    catalogue_structure = Structure.from_file(ROOT / catalogue)
    parsed_id, remote = parsed_response(provider, response_text)
    if parsed_id is not None:
        assert parsed_id == identifier, (provider, identifier, parsed_id)
    matcher = structure_matcher()
    matched = matcher.fit(remote, catalogue_structure)
    assert matched, (provider, identifier, catalogue)
    rms = matcher.get_rms_dist(remote, catalogue_structure)
    rms_value = float(rms[0]) if rms else 0.0
    assert rms_value <= 1e-6, (provider, identifier, rms_value)
    return {
        "kind": "recorded-response",
        "provider": provider,
        "id": identifier,
        "response": response,
        "catalogue": catalogue,
        "matched": True,
        "rms": round(rms_value, 12),
        "atom_count": len(remote),
    }


def live_cod_check(limit: int | None = None) -> int:
    from pymatgen.core import Structure

    document = json.loads((ROOT / MATERIALS).read_text())
    entries = document["materials"]
    if limit is not None:
        entries = entries[:limit]
    matcher = structure_matcher()
    matched = 0
    failures = []
    import re

    for entry in entries:
        catalogue = ROOT / entry["file"]
        catalogue_text = catalogue.read_text()
        embedded = re.search(r"_cod_database_code\s+(\d+)", catalogue_text)
        cod_id = embedded.group(1) if embedded else entry["cod_id"]
        text = None
        error_text = None
        for attempt in range(4):
            try:
                with urllib.request.urlopen(
                    COD_BASE + f"{cod_id}.cif", timeout=60
                ) as response:
                    text = response.read().decode("utf-8", "replace")
                break
            except Exception as error:  # noqa: BLE001 - retried below
                error_text = str(error)
                time.sleep(1.0 + attempt)
        if text is None:
            failures.append(
                {"slug": entry["slug"], "cod_id": cod_id, "reason": error_text}
            )
            continue
        try:
            remote = Structure.from_str(text, fmt="cif")
            reference = Structure.from_file(catalogue)
            if matcher.fit(remote, reference):
                matched += 1
            else:
                failures.append({"slug": entry["slug"], "cod_id": cod_id, "reason": "mismatch"})
        except Exception as error:  # noqa: BLE001 - reported below
            failures.append(
                {"slug": entry["slug"], "cod_id": cod_id, "reason": str(error)}
            )
    print(f"live COD: {matched}/{len(entries)} matched; failures={failures[:3]}")
    return 0 if not failures else 1


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    parser.add_argument(
        "--live",
        action="store_true",
        help="query every COD id in the materials catalogue over HTTP",
    )
    parser.add_argument("--live-limit", type=int, default=None)
    arguments = parser.parse_args()
    if arguments.live:
        return live_cod_check(arguments.live_limit)
    cases = [
        recorded_case(
            "cod",
            "1000041",
            f"{REMOTE}/cod-1000041.cif",
            "tests/materials/nacl.cif",
        ),
        recorded_case(
            "cod",
            "1000043",
            f"{REMOTE}/cod-1000043.cif",
            "tests/materials/caf2.cif",
        ),
        recorded_case(
            "optimade",
            "mp-149",
            f"{REMOTE}/optimade-mp-149.json",
            "tests/corpus/simple/Si.cif",
        ),
        recorded_case(
            "materials-project",
            "mp-149",
            f"{REMOTE}/materials-project-mp-149.json",
            "tests/corpus/simple/Si.cif",
        ),
    ]
    inputs = []
    for case in cases:
        inputs.extend([case["response"], case["catalogue"]])
    document = common.envelope(
        generator="scripts/reference/materials/remote_fetchers.py",
        command="python scripts/reference/materials/remote_fetchers.py",
        inputs=sorted(set(inputs)),
        tool_versions=common.versions("numpy", "pymatgen", "xtalforge"),
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "remote_fetchers", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
