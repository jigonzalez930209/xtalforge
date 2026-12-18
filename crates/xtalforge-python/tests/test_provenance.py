"""Provenance extraction and stable record hashing (Task 24.13.6)."""

import hashlib
import json
from pathlib import Path

import pytest

xtalforge = pytest.importorskip("xtalforge")
ROOT = Path(__file__).parents[3]

RECORD = {
    "schema_version": 1,
    "xtalforge_version": "1.14.2",
    "operation": "pxrd",
    "options": {"source": "Cu", "wavelength": 1.5406},
    "inputs": [
        {
            "name": "sample.cif",
            "sha256": "60a0f78b507f6249a6e29eee34f3f2940188b0b995715a82a03469f5d1586275",
        }
    ],
    "bundles": {"elements": "data-2026.11.13"},
    "seed": 7,
    "timestamp": "2026-11-13T12:00:00Z",
}
DIGEST = "b0236921d96037747f1f987d48d615e56413c40a36b19bf4aa005406db1e7622"

CIF = """data_provenance
_cell_length_a 4
_cell_length_b 4
_cell_length_c 4
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_xtalforge_provenance
;{record}
;
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
C1 C 0 0 0
"""


def test_record_digest_is_stable() -> None:
    canonical = xtalforge.provenance_json(json.dumps(RECORD))
    assert canonical is not None
    assert hashlib.sha256(canonical.encode()).hexdigest() == DIGEST
    assert xtalforge.provenance(canonical) == RECORD


def test_cif_tag_and_comment_are_read_exactly() -> None:
    text = CIF.format(record=json.dumps(RECORD))
    assert xtalforge.provenance(text) == RECORD
    comment = "# xtalforge-provenance: " + json.dumps(RECORD)
    commented = CIF.format(record="null").replace("data_provenance", comment, 1)
    assert xtalforge.provenance(commented) == RECORD


def test_missing_or_invalid_provenance_is_typed() -> None:
    plain = (ROOT / "tests" / "corpus" / "simple" / "NaCl.cif").read_text()
    document = xtalforge.read_structure(plain, "cif")["json"]
    assert xtalforge.provenance(document) is None
    with pytest.raises(xtalforge.XtalforgeError):
        xtalforge.provenance("not a structure")
    with pytest.raises(xtalforge.XtalforgeError):
        xtalforge.provenance(CIF.format(record="not json"))
