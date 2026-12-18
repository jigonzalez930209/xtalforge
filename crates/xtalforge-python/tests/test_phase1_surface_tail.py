"""Integration tests for the Phase 1 builder and surface helpers."""

from pathlib import Path

import xtalforge


def test_place_molecule_surface() -> None:
    slab = """data_slab
_cell_length_a 10
_cell_length_b 10
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Pt1 Pt 0.1 0.1 0.6 1
Pt2 Pt 0.6 0.1 0.6 1
O1 O 0.1 0.1 0.3 1
"""
    methane = """5
methane
C 0.000 0.000 0.000
H 0.629 0.629 0.629
H -0.629 -0.629 0.629
H -0.629 0.629 -0.629
H 0.629 -0.629 -0.629
"""
    placed = xtalforge.place_molecule(slab, methane, site_index=0, offset=2.0)
    assert len(placed["sites"]) == 8
    assert any(site["element"] == "C" for site in placed["sites"])


def test_interop_json_helpers() -> None:
    from xtalforge import _interop_json as interop

    text = (Path(__file__).parents[3] / "tests" / "corpus" / "simple" / "Si.cif").read_text(
        encoding="utf-8"
    )
    structure = xtalforge.Structure.from_cif(text)
    document = interop.document(structure)
    assert document["name"] == "9011998"
    assert len(document["sites"]) == 1
    assert interop.cart([0.5, 0.5, 0.5], structure.lattice.matrix) == [
        2.7154705000000003,
        2.7154705,
        2.7154705,
    ]
    assert interop.jsonable({"a": 1}) == {"a": 1}
    entries = [
        {
            "element": "Si",
            "label": "Si1",
            "coord": [0.0, 0.0, 0.0],
            "occupancy": 1.0,
            "charge": 0.0,
            "group": None,
        }
    ]
    built = interop.build_document(
        "Si", entries, True, [[5.43, 0, 0], [0, 5.43, 0], [0, 0, 5.43]], {}
    )
    assert built["schema_version"] == 1
    assert built["structure"]["sites"][0]["element"] == "Si"
    assert interop.interop(built["structure"]) == {"version": 1}


def test_lattice_matches_and_stack_slabs() -> None:
    slab = """data_slab
_cell_length_a 10
_cell_length_b 10
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
_atom_site_occupancy
Pt1 Pt 0.1 0.1 0.6 1
Pt2 Pt 0.6 0.1 0.6 1
O1 O 0.1 0.1 0.3 1
"""
    matches = xtalforge.lattice_matches(slab, slab, max_index=1)
    assert len(matches) == 1
    assert matches[0]["strain"] == 0.0
    assert abs(matches[0]["area"] - 100.0) < 1e-9
    stacked = xtalforge.stack_slabs(slab, slab, gap=2.0, vacuum=15.0)
    assert len(stacked["sites"]) == 6
    assert stacked["formula"] == "Pt4 O2"
    assert stacked["strain"] == 0.0
    assert abs(stacked["lattice"]["c"] - 23.0) < 1e-9


def test_slab_terminations_surface() -> None:
    text = (Path(__file__).parents[3] / "tests" / "corpus" / "simple" / "Si.cif").read_text(
        encoding="utf-8"
    )
    terminations = xtalforge.slab_terminations(
        text, 1, 0, 0, layers=1, vacuum=10.0
    )
    assert len(terminations) == 4
    assert all(termination["sites"] for termination in terminations)


def test_periodic_slab_clustering_surface() -> None:
    materials = Path(__file__).parents[3] / "tests" / "materials"
    zno = (materials / "zno.cif").read_text(encoding="utf-8")
    zno_terminations = xtalforge.slab_terminations(
        zno, 1, 1, 0, layers=2, vacuum=10.0
    )
    assert len(zno_terminations) == 1
    assert abs(zno_terminations[0]["shift"] - 0.5) < 1e-3
    quartz = (materials / "quartz.cif").read_text(encoding="utf-8")
    quartz_terminations = xtalforge.slab_terminations(
        quartz, 1, 0, 0, layers=4, vacuum=10.0
    )
    assert len(quartz_terminations) == 9
    for termination in quartz_terminations:
        sites = termination["sites"]
        top = max(site["frac"][2] for site in sites)
        normal_height = termination["lattice"]["c"]
        elements = {
            site["element"]
            for site in sites
            if (top - site["frac"][2]) * normal_height < 0.1
        }
        assert elements in ({"O"}, {"Si"})


def test_elastic_tensor_surface() -> None:
    text = (Path(__file__).parents[3] / "tests" / "corpus" / "simple" / "Si.cif").read_text(
        encoding="utf-8"
    )
    tensor = xtalforge.elastic_tensor(text)
    assert len(tensor["stiffness"]) == 6
    assert tensor["evaluations"] == 4
    assert tensor["born_stability"]["stable"] is True
    assert tensor["born_stability"]["lattice_system"] == "cubic"
    assert isinstance(tensor["universal_anisotropy"], float)
    full = xtalforge.elastic_tensor(text, symmetry_reduce=False)
    assert full["evaluations"] == 12
    relaxed = xtalforge.elastic_tensor(
        text, relax_ions=True, max_steps=5, force_tolerance=0.5
    )
    assert relaxed["evaluations"] == 4
    assert relaxed["born_stability"]["stable"] is True
