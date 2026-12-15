"""Batch helpers that preserve input order.

The underlying readers, symmetry search and PXRD calculation release the GIL,
so the worker threads run concurrently. Results are deterministic and indexed
like the input list (AGENTS.md rule 6).
"""

from concurrent.futures import ThreadPoolExecutor
import os

from . import detect_symmetry as _detect_symmetry
from . import pxrd as _pxrd
from . import read as _read


def _map(function, items, threads):
    items = list(items)
    if threads is not None and threads <= 0:
        raise ValueError("threads must be positive")
    if not items:
        return []
    if threads is None:
        workers = min(len(items), os.cpu_count() or 1)
    else:
        workers = min(len(items), threads)
    if workers <= 1:
        return [function(item) for item in items]
    with ThreadPoolExecutor(max_workers=workers) as executor:
        return list(executor.map(function, items))


def read(paths, threads=None):
    """Reads a list of structure paths, preserving input order."""
    return _map(lambda path: _read(str(path)), paths, threads)


def detect_symmetry(
    texts,
    symprec=0.001,
    format_hint=None,
    angle_tolerance=None,
    hall_number=None,
    threads=None,
):
    """Detects symmetry for a list of structure texts."""
    return _map(
        lambda text: _detect_symmetry(
            text,
            format_hint=format_hint,
            symprec=symprec,
            angle_tolerance=angle_tolerance,
            hall_number=hall_number,
        ),
        texts,
        threads,
    )


def pxrd(
    texts,
    radiation="cu-ka",
    max_two_theta=80.0,
    step=0.02,
    format_hint=None,
    threads=None,
):
    """Calculates PXRD for a list of structure texts."""
    return _map(
        lambda text: _pxrd(
            text,
            radiation=radiation,
            max_two_theta=max_two_theta,
            step=step,
            format_hint=format_hint,
            threads=1,
        ),
        texts,
        threads,
    )
