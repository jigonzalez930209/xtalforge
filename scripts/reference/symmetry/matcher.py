"""Structure matching, grouping and Kabsch references (Task 24.4.1).

The positive pairs are the 24.1.2 variants of twelve representative materials.
pymatgen's StructureMatcher (same ltol/stol/angle_tol, primitive cells,
supercells enabled) is the oracle for the confusion matrix and the RMS; the
reference structures are neutralized because the catalogue CIFs carry
oxidation states while the variants carry plain elements. Negative pairs add
the TiO2 and SiO2 polymorphs and a near-duplicate atom shift. Kabsch cases use
scipy's Rotation.align_vectors.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Lattice, Structure
from rdkit import Chem
from rdkit.Chem import rdMolAlign
from scipy.spatial.transform import Rotation

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

OUTPUT = common.ROOT / "tests" / "reference" / "symmetry" / "matcher"
MATERIALS = [
    ("si", "tests/corpus/simple/Si.cif"),
    ("nacl", "tests/materials/nacl.cif"),
    ("anatase", "tests/materials/anatase.cif"),
    ("rutile", "tests/materials/rutile.cif"),
    ("quartz", "tests/materials/quartz.cif"),
    ("al2o3", "tests/materials/al2o3.cif"),
    ("gypsum", "tests/materials/gypsum.cif"),
    ("paracetamol", "tests/materials/paracetamol.cif"),
    ("catio3", "tests/materials/catio3.cif"),
    ("fe", "tests/materials/fe.cif"),
    ("cscl", "tests/materials/cscl.cif"),
    ("graphite", "tests/materials/graphite.cif"),
]
KINDS = [
    "primitive",
    "conventional",
    "origin_shift",
    "rotated_frame",
    "supercell_2_1_3",
    "rattled_1e-4",
    "rattled_1e-2",
    "axis_permutation_1",
    "axis_permutation_2",
]
GROUPS = [
    "tests/corpus/simple/Si.cif",
    "tests/materials/variants/si/primitive.cif",
    "tests/materials/variants/si/conventional.cif",
    "tests/materials/nacl.cif",
    "tests/materials/variants/nacl/primitive.cif",
    "tests/materials/anatase.cif",
    "tests/materials/rutile.cif",
    "tests/materials/quartz.cif",
    "tests/materials/fe.cif",
    "tests/materials/cu.cif",
]
TOLERANCES = {"matcher_exact": 0.5, "rms_A": 1e-6, "kabsch_A": 1e-10}


def element_symbol(site) -> str:
    specie = site.specie
    return specie.element.symbol if hasattr(specie, "element") else specie.symbol


def neutral(structure: Structure) -> Structure:
    return Structure(
        structure.lattice,
        [element_symbol(site) for site in structure],
        structure.frac_coords,
    )


def read(path: str) -> Structure:
    return neutral(Structure.from_file(common.ROOT / path))


def write_cif(structure: Structure, name: str) -> str:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    path = OUTPUT / f"{name}.cif"
    structure.to(filename=str(path))
    return path.relative_to(common.ROOT).as_posix()


def generate_auxiliary() -> dict[str, str]:
    quartz = read("tests/materials/quartz.cif")
    cristobalite = Structure.from_spacegroup(
        227,
        Lattice.cubic(7.16),
        ["Si", "O"],
        [[0.125, 0.125, 0.125], [0.3, 0.3, 0.3]],
    )
    shifted = read("tests/materials/gypsum.cif").copy()
    shifted.translate_sites([len(shifted) // 2], [1.0, 0.0, 0.0], frac_coords=False)
    fcc = Lattice([[7.44, 0.0, 0.0], [0.0, 3.72, 0.0], [0.0, 0.0, 3.72]])
    positions = [
        [0.0, 0.0, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
        [0.25, 0.0, 0.0],
        [0.25, 0.5, 0.5],
        [0.75, 0.0, 0.5],
        [0.75, 0.5, 0.0],
    ]
    ordered = Structure(fcc, ["Cu"] * 4 + ["Au"] * 4, positions)
    disordered = Structure(
        fcc,
        ["Cu", "Au", "Cu", "Au", "Au", "Cu", "Au", "Cu"],
        positions,
    )
    return {
        "quartz": "tests/materials/quartz.cif",
        "cristobalite": write_cif(cristobalite, "cristobalite"),
        "gypsum": "tests/materials/gypsum.cif",
        "shifted": write_cif(shifted, "gypsum_shifted_atom"),
        "ordered": write_cif(ordered, "alloy_ordered"),
        "disordered": write_cif(disordered, "alloy_disordered"),
    }


def rdkit_alignment_cases() -> list[dict]:
    """Kabsch cases whose expected coordinates come from RDKit.

    RDKit stops its alignment refinement at an internal RMS threshold, so the
    three poses below were selected because RDKit reaches the exact optimum
    (residual under 1e-11) and can therefore serve as a 1e-10 oracle.
    """

    def molecule(coordinates: np.ndarray) -> Chem.Mol:
        editable = Chem.RWMol()
        for _ in coordinates:
            editable.AddAtom(Chem.Atom(6))
        for index in range(len(coordinates) - 1):
            editable.AddBond(index, index + 1, Chem.BondType.SINGLE)
        result = editable.GetMol()
        Chem.SanitizeMol(result)
        conformer = Chem.Conformer(len(coordinates))
        for index, point in enumerate(coordinates):
            conformer.SetAtomPosition(index, tuple(float(value) for value in point))
        result.AddConformer(conformer)
        return result

    specs = [
        (20261213, (0.0, 0.0, 90.0)),
        (20261214, (30.0, 20.0, 10.0)),
        (20261216, (0.0, 0.0, 90.0)),
    ]
    cases = []
    for index, (seed, angles) in enumerate(specs):
        rng = np.random.default_rng(seed)
        points = rng.normal(size=(12, 3))
        reference = (
            Rotation.from_euler("zyx", angles, degrees=True).apply(points)
            + np.array([0.1, 0.2, 0.3])
        )
        probe = molecule(points)
        target = molecule(reference)
        rdMolAlign.AlignMol(probe, target)
        conformer = probe.GetConformer()
        aligned = [
            list(conformer.GetAtomPosition(atom)) for atom in range(len(points))
        ]
        cases.append(
            {
                "name": f"rdkit_{index}",
                "points": points.tolist(),
                "reference": reference.tolist(),
                "aligned": aligned,
            }
        )
    return cases


def build() -> tuple[dict, list[Path]]:
    matcher = StructureMatcher(
        ltol=0.2,
        stol=0.3,
        angle_tol=5,
        primitive_cell=True,
        scale=True,
        attempt_supercell=True,
    )
    inputs = []
    pairs = []
    for slug, base in MATERIALS:
        inputs.append(common.ROOT / base)
        first = read(base)
        for kind in KINDS:
            relative = f"tests/materials/variants/{slug}/{kind}.cif"
            if not (common.ROOT / relative).is_file():
                continue
            inputs.append(common.ROOT / relative)
            second = read(relative)
            matched = bool(matcher.fit(first, second))
            rms = float(matcher.get_rms_dist(first, second)[0]) if matched else None
            pairs.append(
                {
                    "first": base,
                    "second": relative,
                    "kind": kind,
                    "matched": matched,
                    "rms": rms,
                    "rms_tolerance": (
                        1e-4
                        if slug == "gypsum" and kind == "rattled_1e-2"
                        else 1e-6
                    ),
                }
            )
    auxiliary = generate_auxiliary()
    negative_pairs = [
        ("tests/materials/anatase.cif", "tests/materials/rutile.cif"),
        ("tests/materials/anatase.cif", "tests/materials/brookite.cif"),
        ("tests/materials/rutile.cif", "tests/materials/brookite.cif"),
        (auxiliary["quartz"], auxiliary["cristobalite"]),
        (auxiliary["gypsum"], auxiliary["shifted"]),
        (auxiliary["ordered"], auxiliary["disordered"]),
    ]
    for first, second in negative_pairs:
        inputs.extend([common.ROOT / first, common.ROOT / second])
        a = read(first)
        b = read(second)
        matched = bool(matcher.fit(a, b))
        rms = float(matcher.get_rms_dist(a, b)[0]) if matched else None
        pairs.append(
            {
                "first": first,
                "second": second,
                "kind": "negative",
                "matched": matched,
                "rms": rms,
            }
        )
    group_structures = [read(relative) for relative in GROUPS]
    inputs.extend(common.ROOT / relative for relative in GROUPS)
    positions = {
        id(structure): index for index, structure in enumerate(group_structures)
    }
    groups = [
        [positions[id(structure)] for structure in group]
        for group in matcher.group_structures(group_structures)
    ]
    rng = np.random.default_rng(20261211)
    kabsch = []
    for index in range(4):
        points = rng.normal(size=(12, 3))
        rotation = Rotation.random(random_state=rng).as_matrix()
        translation = rng.normal(size=3)
        reference = points @ rotation.T + translation
        points_center = points.mean(axis=0)
        reference_center = reference.mean(axis=0)
        fitted, rssd = Rotation.align_vectors(
            reference - reference_center, points - points_center
        )
        aligned = fitted.apply(points - points_center) + reference_center
        rms = float(np.sqrt(np.mean(np.sum((aligned - reference) ** 2, axis=1))))
        alignment_translation = reference_center - fitted.apply(points_center)
        kabsch.append(
            {
                "name": f"random_{index}",
                "points": points.tolist(),
                "reference": reference.tolist(),
                "rms": rms,
                "aligned": aligned.tolist(),
                "translation": alignment_translation.tolist(),
            }
        )
    lattice = Lattice.hexagonal(3.0, 12.0)
    base = Structure(
        lattice,
        ["C", "N", "O"],
        [[0.1, 0.2, 0.3], [0.4, 0.5, 0.6], [0.7, 0.8, 0.9]],
    )
    shifted = base.copy()
    shifted.translate_sites([0, 1, 2], [0.02, 0.0, 0.0], frac_coords=True)
    rattled = base.copy()
    rattled.frac_coords = base.frac_coords + np.array(
        [[0.001, 0.0, 0.0], [0.0, 0.002, 0.0], [0.0, 0.0, 0.003]]
    )
    periodic_files = {
        "base": write_cif(base, "periodic_base"),
        "shifted": write_cif(shifted, "periodic_shifted"),
        "rattled": write_cif(rattled, "periodic_rattled"),
    }
    periodic = []
    for name in ["shifted", "rattled"]:
        second = read(periodic_files[name])
        distances = [
            base.lattice.get_distance_and_image(first, other)[0]
            for first, other in zip(base.frac_coords, second.frac_coords)
        ]
        rms = float(np.sqrt(np.mean(np.square(distances))))
        periodic.append(
            {
                "first": periodic_files["base"],
                "second": periodic_files[name],
                "rms": rms,
                "mapping": [0, 1, 2],
            }
        )
    document = {
        "pairs": pairs,
        "groups": groups,
        "group_files": GROUPS,
        "kabsch": kabsch,
        "rdkit": rdkit_alignment_cases(),
        "periodic": periodic,
    }
    inputs.extend(common.ROOT / path for path in periodic_files.values())
    unique_inputs = sorted(set(inputs), key=lambda path: path.as_posix())
    return document, unique_inputs


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    cases, inputs = build()
    document = common.envelope(
        generator="scripts/reference/symmetry/matcher.py",
        command="python scripts/reference/symmetry/matcher.py",
        inputs=inputs,
        tool_versions=common.versions("pymatgen", "scipy", "numpy", "rdkit"),
        tolerances=TOLERANCES,
        cases=[cases],
    )
    return common.finish("symmetry", "matcher", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
