"""Downloads and verifies the campaign archives (Task 24.0.7).

    python scripts/reference/campaign/download.py --list
    python scripts/reference/campaign/download.py --dataset core_mof --root target/campaign
    python scripts/reference/campaign/download.py --dataset cod --root target/campaign
    python scripts/reference/campaign/download.py --dataset qmof --root target/campaign

The QMOF download also extracts its nested relaxed-structure archive. Transient
HTTP failures are retried; rerunning resumes the per-file COD sample.

Only derived numbers are committed; the archives stay in ``target/`` (rule 9).
"""

from __future__ import annotations

import argparse
import concurrent.futures
import gzip
import hashlib
import json
import shutil
import sys
import tarfile
import time
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
SOURCES = ROOT / "scripts" / "reference" / "campaign" / "sources.json"


def digest(path: Path) -> tuple[str, str]:
    md5 = hashlib.md5()
    sha256 = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            md5.update(chunk)
            sha256.update(chunk)
    return md5.hexdigest(), sha256.hexdigest()


def fetch(url: str, destination: Path) -> None:
    destination.parent.mkdir(parents=True, exist_ok=True)
    if destination.is_file():
        print(f"cached {destination}")
        return
    print(f"fetching {url}")
    partial = destination.with_suffix(destination.suffix + ".part")
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=120) as response, partial.open("wb") as handle:
                shutil.copyfileobj(response, handle, length=1 << 20)
            partial.replace(destination)
            return
        except Exception:  # noqa: BLE001 - retried below
            if attempt == 3:
                raise
            time.sleep(1.0 + attempt)


def safe_extract(archive: Path, destination: Path, kind: str) -> None:
    destination.mkdir(parents=True, exist_ok=True)
    if kind == "zip":
        with zipfile.ZipFile(archive) as bundle:
            for member in bundle.namelist():
                target = (destination / member).resolve()
                if not str(target).startswith(str(destination.resolve())):
                    raise SystemExit(f"unsafe archive member: {member}")
            bundle.extractall(destination)
    elif kind == "tar.gz":
        with tarfile.open(archive, "r:gz") as bundle:
            bundle.extractall(destination, filter="data")
    elif kind == "gzip":
        target = destination / archive.name.removesuffix(".gz")
        with gzip.open(archive, "rb") as source, target.open("wb") as sink:
            shutil.copyfileobj(source, sink, length=1 << 20)


def download(source: dict, name: str, root: Path, workers: int = 1) -> None:
    directory = root / name
    if "files_sha256" in source:
        for file_name, expected in source["files_sha256"].items():
            destination = directory / file_name
            fetch(source["url"] + file_name, destination)
            _, sha256 = digest(destination)
            if sha256 != expected:
                raise SystemExit(f"checksum mismatch for {file_name}: {sha256}")
            safe_extract(destination, directory, "gzip")
        return
    if source.get("archive") == "cif-list":
        sample = json.loads((ROOT / source["sample"]).read_text())
        pending = [
            cod_id
            for cod_id in sample["ids"]
            if not (directory / f"{cod_id}.cif").is_file()
        ]
        def one(cod_id: str) -> None:
            fetch(f"{source['url']}{cod_id}.cif", directory / f"{cod_id}.cif")
        if workers > 1:
            with concurrent.futures.ThreadPoolExecutor(max_workers=workers) as pool:
                list(pool.map(one, pending))
        else:
            for cod_id in pending:
                one(cod_id)
        return
    suffix = ".zip" if source["archive"] == "zip" else ".tar.gz"
    archive = directory / (name + suffix)
    fetch(source["url"], archive)
    md5, _ = digest(archive)
    if md5 != source["md5"]:
        raise SystemExit(f"checksum mismatch for {name}: {md5}")
    safe_extract(archive, directory, source["archive"])
    if name == "qmof":
        nested = directory / "qmof_database" / "relaxed_structures.zip"
        if nested.is_file():
            safe_extract(nested, directory / "relaxed_structures", "zip")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", default=None)
    parser.add_argument("--root", default="target/campaign")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--list", action="store_true")
    arguments = parser.parse_args()
    sources = json.loads(SOURCES.read_text())["sources"]
    if arguments.list:
        for name, source in sources.items():
            print(f"{name:10} {source['title']} [{source['license']}]")
        return 0
    selected = [arguments.dataset] if arguments.dataset else list(sources)
    for name in selected:
        if name not in sources:
            print(f"unknown dataset: {name}", file=sys.stderr)
            return 2
        download(sources[name], name, ROOT / arguments.root, arguments.workers)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
