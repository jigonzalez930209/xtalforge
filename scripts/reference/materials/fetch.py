"""Builds the reference materials catalogue from the COD (Task 24.1.1).

Each specification names the COD full-text query, the expected space-group
number and the expected formula. The script keeps the entry with the lowest
R factor, downloads its CIF, verifies it with gemmi and spglib, and writes
`tests/materials/<slug>.cif` plus `tests/materials/materials.json` with the
COD identifier, DOI, licence and experimental cell. Responses are cached in
`target/cod-cache/`, which is not committed.

    python scripts/reference/materials/fetch.py --list
    python scripts/reference/materials/fetch.py --only si,quartz
"""

from __future__ import annotations

import argparse
import hashlib
import json
import re
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
MATERIALS = ROOT / "tests" / "materials"
CACHE = ROOT / "target" / "cod-cache"
BASE = "https://www.crystallography.net/cod/"

# slug, name, query, space group, formula (heavy atoms unless molecular)
SPECS = [
    ("si", "Silicon", "text=silicon", 227, {"Si": 1}),
    ("diamond", "Diamond", "text=diamond", 227, {"C": 1}),
    ("cu", "Copper", "text=copper", 225, {"Cu": 1}),
    ("al", "Aluminium", "text=aluminium", 225, {"Al": 1}),
    ("fe", "alpha-Iron", "text=iron", 229, {"Fe": 1}),
    ("w", "Tungsten", "text=tungsten", 229, {"W": 1}),
    ("mg", "Magnesium", "text=magnesium", 194, {"Mg": 1}),
    ("ti", "Titanium", "text=titanium", 194, {"Ti": 1}),
    ("zn", "Zinc", "text=zinc", 194, {"Zn": 1}),
    ("graphite", "Graphite", "text=graphite", 194, {"C": 1}),
    ("nacl", "Halite", "text=halite", 225, {"Na": 1, "Cl": 1}),
    ("mgo", "Periclase", "text=periclase", 225, {"Mg": 1, "O": 1}),
    ("caf2", "Fluorite", "text=fluorite", 225, {"Ca": 1, "F": 2}),
    ("cscl", "Caesium chloride", "text=caesium chloride", 221, {"Cs": 1, "Cl": 1}),
    ("zns", "Sphalerite", "text=sphalerite", 216, {"Zn": 1, "S": 1}),
    ("zno", "Zincite", "text=zincite", 186, {"Zn": 1, "O": 1}),
    ("gan", "Gallium nitride", "text=gallium nitride", 186, {"Ga": 1, "N": 1}),
    ("rutile", "Rutile", "text=rutile", 136, {"Ti": 1, "O": 2}),
    ("anatase", "Anatase", "text=anatase", 141, {"Ti": 1, "O": 2}),
    ("brookite", "Brookite", "text=brookite", 61, {"Ti": 1, "O": 2}),
    ("al2o3", "Corundum", "text=corundum", 167, {"Al": 2, "O": 3}),
    ("quartz", "alpha-Quartz", "text=quartz", (152, 154), {"Si": 1, "O": 2}),
    ("calcite", "Calcite", "text=calcite", 167, {"Ca": 1, "C": 1, "O": 3}),
    ("srtio3", "Strontium titanate", "text=strontium titanate", 221, {"Sr": 1, "Ti": 1, "O": 3}),
    ("batio3", "Barium titanate", "text=barium titanate", 99, {"Ba": 1, "Ti": 1, "O": 3}),
    ("catio3", "Calcium titanate", "text=calcium titanate", 62, {"Ca": 1, "Ti": 1, "O": 3}),
    ("mgal2o4", "Spinel", "text=spinel", 227, {"Mg": 1, "Al": 2, "O": 4}),
    ("fe3o4", "Magnetite", "text=magnetite", 227, {"Fe": 3, "O": 4}),
    ("lifepo4", "Triphylite", "text=triphylite", 62, {"Li": 1, "Fe": 1, "P": 1, "O": 4}),
    ("licoo2", "Lithium cobalt oxide", "text=lithium cobalt oxide", 166, {"Li": 1, "Co": 1, "O": 2}),
    ("mos2", "Molybdenite", "text=molybdenite", 194, {"Mo": 1, "S": 2}),
    ("hbn", "Hexagonal boron nitride", "text=boron nitride", 194, {"B": 1, "N": 1}),
    ("zro2", "Baddeleyite", "text=baddeleyite", 14, {"Zr": 1, "O": 2}),
    ("gypsum", "Gypsum", "text=gypsum", 15, {"Ca": 1, "S": 1, "O": 6, "H": 4}),
    ("ice", "Ice Ih", "text=ice", 194, {"H": 2, "O": 1}),
    ("urea", "Urea", "text=urea", 113, {"C": 1, "H": 4, "N": 2, "O": 1}),
    ("benzene", "Benzene", "text=benzene", 61, {"C": 6, "H": 6}),
    ("naphthalene", "Naphthalene", "text=naphthalene", 14, {"C": 10, "H": 8}),
    ("paracetamol", "Paracetamol", "text=paracetamol", 14, {"C": 8, "H": 9, "N": 1, "O": 2}),
    ("aspirin", "Aspirin", "text=aspirin", 14, {"C": 9, "H": 8, "O": 4}),
    ("glycine", "alpha-Glycine", "text=glycine", 14, {"C": 2, "H": 5, "N": 1, "O": 2}),
    ("mno", "Manganese oxide", "text=manganese oxide", 225, {"Mn": 1, "O": 1}),
    ("nio", "Nickel oxide", "text=nickel oxide", 225, {"Ni": 1, "O": 1}),
    ("fe2o3", "Hematite", "text=hematite", 167, {"Fe": 2, "O": 3}),
    ("cr2o3", "Eskolaite", "text=eskolaite", 167, {"Cr": 2, "O": 3}),
    ("cu3au", "Cu3Au", "text=copper gold", 221, {"Cu": 3, "Au": 1}),
    ("cuau", "CuAu", "text=copper gold", 123, {"Cu": 1, "Au": 1}),
    ("feal", "Iron aluminide", "text=iron aluminide", 221, {"Fe": 1, "Al": 1}),
]


CORPUS = [
    ("diamond", "Diamond", "diamond", 227, {"C": 1}),
    ("cu", "Copper", "Cu", 225, {"Cu": 1}),
    ("fe", "alpha-Iron", "Fe", 229, {"Fe": 1}),
    ("nacl", "Halite", "NaCl", 225, {"Na": 1, "Cl": 1}),
    ("cscl", "Caesium chloride", "CsCl", 221, {"Cs": 1, "Cl": 1}),
    ("zno", "Zincite", "ZnO", 186, {"Zn": 1, "O": 1}),
]


def cache_key(query: str) -> Path:
    digest = hashlib.sha256(query.encode()).hexdigest()[:16]
    return CACHE / f"{digest}.json"


def fetch_text(url: str) -> str:
    import http.client
    import time
    import urllib.parse

    if "result?" in url:
        base, query = url.split("result?", 1)
        url = base + "result?" + urllib.parse.quote(query, safe="=&")
    last_error = None
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=180) as response:
                try:
                    return response.read().decode("utf-8", "ignore")
                except http.client.IncompleteRead as error:
                    # The COD result endpoint closes large chunked responses
                    # early; the partial JSON still feeds the streaming parser.
                    return error.partial.decode("utf-8", "ignore")
        except Exception as error:  # noqa: BLE001 - retried below
            last_error = error
            time.sleep(1.5 * (attempt + 1))
    raise last_error


def entries(query: str) -> list[dict]:
    CACHE.mkdir(parents=True, exist_ok=True)
    path = cache_key(query)
    if not path.is_file():
        path.write_text(fetch_text(f"{BASE}result?{query}&format=json"))
    text = path.read_text()
    decoder = json.JSONDecoder()
    results = []
    index = text.find("{")
    while index >= 0 and index < len(text):
        try:
            entry, end = decoder.raw_decode(text, index)
        except json.JSONDecodeError:
            break
        if isinstance(entry, dict):
            results.append(entry)
        index = text.find("{", end)
    return results


def composition(formula: str) -> dict[str, float]:
    counts: dict[str, float] = {}
    for element, number in re.findall(r"([A-Z][a-z]?)([0-9.]*)", formula):
        value = float(number) if number else 1.0
        counts[element] = counts.get(element, 0.0) + value
    return counts


def same_composition(actual: str, expected: dict[str, float]) -> bool:
    counts = composition(actual)
    if not counts or set(counts) != set(expected):
        return False
    scales = [counts[element] / value for element, value in expected.items() if value]
    if not scales or min(scales) <= 0:
        return False
    return max(scales) - min(scales) <= 1e-6 * max(scales)


def score(entry: dict) -> float:
    value = entry.get("Rall")
    try:
        return float(value) if value not in (None, "", "?") else 1e9
    except (TypeError, ValueError):
        return 1e9


def select(entries: list[dict], sg, formula: dict[str, float]) -> dict | None:
    accepted = {str(value) for value in (sg if isinstance(sg, (list, tuple)) else (sg,))}
    candidates = [
        entry
        for entry in entries
        if str(entry.get("sgNumber")) in accepted
        and same_composition(str(entry.get("formula", "")), formula)
    ]
    return min(candidates, key=score) if candidates else None


def verify(path: Path, sg: int, chosen_z: object = None) -> dict:
    import gemmi
    import spglib
    from pymatgen.core import Structure

    small = gemmi.read_small_structure(str(path))
    structure = Structure.from_file(str(path))
    if not structure.is_ordered:
        structure = structure.copy()
        for site in structure:
            amounts = list(site.species.items())
            site.species = max(amounts, key=lambda item: item[1])[0]
    dataset = spglib.get_symmetry_dataset(
        (structure.lattice.matrix, structure.frac_coords, structure.atomic_numbers),
        symprec=1e-3,
    )
    if dataset is None:
        raise ValueError("spglib returned no dataset")
    return {
        "sg_number": int(dataset.number),
        "hall_number": int(dataset.hall_number),
        "sg_symbol": str(dataset.international),
        "cell": [
            small.cell.a,
            small.cell.b,
            small.cell.c,
            small.cell.alpha,
            small.cell.beta,
            small.cell.gamma,
        ],
        "volume": small.cell.volume,
        "z": int(round(float(chosen_z))) if str(chosen_z).replace(".", "", 1).isdigit() else None,
        "density": structure.density,
    }


def build_corpus_record(slug, name, path, sg, formula, block) -> dict | None:
    verified = verify(path, sg, None)
    accepted = {int(value) for value in (sg if isinstance(sg, (list, tuple)) else (sg,))}
    if verified["sg_number"] not in accepted:
        print(f"MISMATCH {slug}: corpus detects {verified['sg_number']} not {sg}", file=sys.stderr)
        return None
    return {
        "slug": slug,
        "name": name,
        "file": path.relative_to(ROOT).as_posix(),
        "formula": formula,
        "cod_id": block,
        "doi": None,
        "license": "CC0",
        "source": "Crystallography Open Database",
        "temperature_k": None,
        **verified,
    }


def build_one(spec: tuple) -> dict | None:
    slug, name, query, sg, formula = spec
    chosen = select(entries(query), sg, formula)
    if chosen is None:
        print(f"MISS {slug}: no COD entry with space group {sg} and formula {formula}", file=sys.stderr)
        return None
    cod_id = str(chosen["file"])
    destination = MATERIALS / f"{slug}.cif"
    if not destination.is_file():
        destination.parent.mkdir(parents=True, exist_ok=True)
        destination.write_text(fetch_text(f"{BASE}{cod_id}.cif"))
    verified = verify(destination, sg, chosen.get("Z"))
    accepted = {int(value) for value in (sg if isinstance(sg, (list, tuple)) else (sg,))}
    if verified["sg_number"] not in accepted:
        print(
            f"MISMATCH {slug}: COD {cod_id} detects {verified['sg_number']} not {sg}",
            file=sys.stderr,
        )
        return None
    return {
        "slug": slug,
        "name": name,
        "file": destination.relative_to(ROOT).as_posix(),
        "formula": formula,
        "cod_id": cod_id,
        "doi": chosen.get("doi") or None,
        "license": "CC0",
        "source": "Crystallography Open Database",
        "temperature_k": chosen.get("celltemp"),
        **verified,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--list", action="store_true")
    parser.add_argument("--only", default=None)
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    if arguments.list:
        for spec in SPECS:
            print(f"{spec[0]:14} {spec[1]:28} sg {spec[3]}")
        return 0
    selected = SPECS
    if arguments.only:
        wanted = set(arguments.only.split(","))
        selected = [spec for spec in SPECS if spec[0] in wanted]
    if arguments.check:
        errors = 0
        records = json.loads((MATERIALS / "materials.json").read_text()).get("materials", [])
        for record in records:
            path = ROOT / record["file"]
            if not path.is_file():
                print(f"missing {path}", file=sys.stderr)
                errors += 1
                continue
            verified = verify(path, record["sg_number"], record.get("z"))
            if verified["sg_number"] != record["sg_number"]:
                print(
                    f"{record['slug']}: {verified['sg_number']} != {record['sg_number']}",
                    file=sys.stderr,
                )
                errors += 1
            if not record.get("license"):
                print(f"{record['slug']}: no license", file=sys.stderr)
                errors += 1
        print(f"{len(records)} materials, {errors} errors")
        return 1 if errors else 0
    records = []
    existing = MATERIALS / "materials.json"
    if existing.is_file():
        records = json.loads(existing.read_text()).get("materials", [])
    by_slug = {record["slug"]: record for record in records}
    for slug, name, corpus_name, sg, formula in CORPUS:
        source = ROOT / "tests" / "corpus" / "simple" / f"{corpus_name}.cif"
        if not source.is_file():
            continue
        destination = MATERIALS / f"{slug}.cif"
        if not destination.is_file():
            destination.write_text(source.read_text())
        text = source.read_text()
        block = next((line.split("_", 1)[1] for line in text.splitlines() if line.startswith("data_")), None)
        record = build_corpus_record(slug, name, destination, sg, formula, block)
        if record is not None:
            by_slug[slug] = record
            print(f"ok {slug:14} corpus {'COD ' + str(block) if block else ''}")
    for spec in selected:
        try:
            record = build_one(spec)
        except Exception as error:  # noqa: BLE001 - report and keep the catalogue
            print(f"ERROR {spec[0]}: {error}", file=sys.stderr)
            continue
        if record is not None:
            by_slug[record["slug"]] = record
            print(f"ok {record['slug']:14} COD {record['cod_id']:8} sg {record['sg_number']}")
    MATERIALS.mkdir(parents=True, exist_ok=True)
    document = {
        "generated_by": "scripts/reference/materials/fetch.py",
        "license": "CIFs from the COD are CC0; see each record",
        "materials": sorted(by_slug.values(), key=lambda record: record["slug"]),
    }
    existing.write_text(json.dumps(document, indent=2) + "\n")
    print(f"wrote {existing.relative_to(ROOT)} ({len(document['materials'])} materials)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
