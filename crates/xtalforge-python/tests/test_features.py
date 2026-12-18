"""Smoke tests for the Phase 9 Python surface."""

import xtalforge

CIF = """data_Si
_cell_length_a 5.430941
_cell_length_b 5.430941
_cell_length_c 5.430941
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_symmetry_space_group_name_H-M 'F d -3 m'
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
Si1 Si 0 0 0
"""


def test_matcher_and_miller_indices() -> None:
    result = xtalforge.match_structures(CIF, CIF)
    assert result["matched"] is True
    assert result["rms"] < 1e-6
    indices = xtalforge.unique_miller_indices(CIF, max_index=1)
    assert any(
        tuple(index["hkl"]) == (1, 0, 0) and index["multiplicity"] == 6
        for index in indices
    )
    from pathlib import Path

    magnesium = (
        Path(__file__).parents[3] / "tests" / "materials" / "mg.cif"
    ).read_text(encoding="utf-8")
    hexagonal = xtalforge.unique_miller_indices(
        magnesium, max_index=3, symprec=0.01
    )
    assert len(hexagonal) == 29
    assert any(
        tuple(index["hkl"]) == (1, 0, 0) and index["multiplicity"] == 6
        for index in hexagonal
    )
    assert not any(tuple(index["hkl"]) == (0, 1, 0) for index in hexagonal)


def test_deform_and_rattle_are_deterministic() -> None:
    scaled = xtalforge.deform(CIF, volume=200.0)
    assert abs(scaled["volume"] - 200.0) < 1e-6
    first = xtalforge.rattle(CIF, amplitude=0.01, seed=7)
    second = xtalforge.rattle(CIF, amplitude=0.01, seed=7)
    assert first["max_displacement"] == second["max_displacement"]


def test_local_environment_and_rdf() -> None:
    report = xtalforge.voronoi(CIF, cutoff=4.0)
    assert len(report["cells"]) == 8
    assert abs(report["total_volume"] - 160.1862572980187) < 0.1
    rdf = xtalforge.radial_distribution(CIF, rmax=4.0, bin=0.05)
    assert len(rdf["r"]) == 80
    assert len(rdf["partial"]) >= 1


def test_eos_and_hull() -> None:
    fit = xtalforge.eos_fit(
        [(18.0, 1.0), (19.0, 0.4), (20.0, 0.0), (21.0, 0.5), (22.0, 1.6)]
    )
    assert 18.0 < fit["v0"] < 22.0
    hull = xtalforge.convex_hull(
        [
            ("A", {"A": 1.0}, 0.0),
            ("B", {"B": 1.0}, 0.0),
            ("AB", {"A": 1.0, "B": 1.0}, -1.0),
        ]
    )
    assert hull["points"][2]["stable"] is True


def test_special_quasirandom_surface() -> None:
    cif = """data_sqs
_cell_length_a 4
_cell_length_b 4
_cell_length_c 4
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
Zn1 Zn 0 0 0 0.5
O1 O 0 0 0 0.5
"""
    first = xtalforge.special_quasirandom(
        cif, supercell=(2, 2, 2), seed=7, iterations=200
    )
    second = xtalforge.special_quasirandom(
        cif, supercell=(2, 2, 2), seed=7, iterations=200
    )
    assert first["n_sites"] == 8
    assert first["formula"] == "O4 Zn4"
    assert len(first["assignment"]) == 8
    assert first["objective"] >= 0.0
    assert first["assignment"] == second["assignment"]


def test_edits_and_defects() -> None:
    edited = xtalforge.edit_structure(
        CIF, species=[("Si", "Ge")], fraction=0.5, seed=3
    )
    assert sorted(edited["formula"].split()) in (["Ge4", "Si4"], ["Si4", "Ge4"])
    defects = xtalforge.vacancies(CIF, min_image=8.0)
    assert len(defects) == 1
    assert len(defects[0]["sites"]) == 56
    substitutions = xtalforge.substitutions(CIF, "Ge", min_image=8.0)
    assert len(substitutions) == 1
    interstitials = xtalforge.interstitials(CIF, "H", min_image=8.0)
    assert len(interstitials) == 2


def test_multicomponent_sqs_multi_sublattice_surface() -> None:
    cif = """data_multi_sqs
_cell_length_a 4
_cell_length_b 4
_cell_length_c 4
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
Na1 Na 0 0 0 0.5
K1 K 0 0 0 0.5
Cl1 Cl 0.5 0.5 0.5 0.5
Br1 Br 0.5 0.5 0.5 0.5
"""
    options = dict(
        supercell=(2, 1, 1),
        seed=17,
        cutoff=4.5,
        iterations=200,
        max_order=3,
    )
    first = xtalforge.multicomponent_sqs(cif, **options)
    second = xtalforge.multicomponent_sqs(cif, **options)
    assert first["assignment"] == second["assignment"]
    assert len(first["assignment"]) == 4
    assert first["species"] == ["Br", "Cl", "K", "Na"]
    assert first["fractions"] == [0.25, 0.25, 0.25, 0.25]
    assert len(first["pair_shells"]) > 0
    assert first["objective"] >= 0.0
    assert first["n_atoms"] == 4
