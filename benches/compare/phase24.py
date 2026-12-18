"""Phase 24 domain benchmarks against the installed reference libraries (Task 24.14.8).

Each case performs the same scientific operation as the matching validation
domain and returns a compact summary. The reference libraries are imported
lazily; missing tools remove their cases from the run and are reported in the
unavailable map so the result document remains honest about coverage.
"""

from __future__ import annotations

import io
import warnings
from pathlib import Path

from suite import Case, MOF5_TEXT, SI_TEXT

ROOT = Path(__file__).resolve().parents[2]
WATER_TEXT = (ROOT / "tests" / "materials" / "molecules" / "water.xyz").read_text()
SI_SOURCE = (ROOT / "tests" / "materials" / "variants" / "si" / "source.cif").read_text()
SI_SHIFTED = (ROOT / "tests" / "materials" / "variants" / "si" / "origin_shift.cif").read_text()
VASPRUN_TEXT = (
    ROOT
    / "crates"
    / "xtalforge-engines"
    / "tests"
    / "fixtures"
    / "engines"
    / "vasp"
    / "vasprun.xml"
).read_text()

TASK_INFO = {
    "matching": {
        "title": "Structure matching",
        "input": "Si source and origin-shifted CIF",
        "description": "Decide whether two structures match up to basis, origin and permutation.",
        "timed": "both CIF texts to the matched flag",
        "references": ["pymatgen"],
        "unavailable": {"spglib": "spglib has no structure matcher", "ase": "ASE has no structure matcher"},
    },
    "slab": {
        "title": "Slab construction",
        "input": "tests/corpus/simple/Si.cif (100), 10 A vacuum",
        "description": "Build the (100) slab with one conventional repeat (8 atoms).",
        "timed": "CIF text to the slab structure and atom count",
        "references": ["pymatgen"],
        "unavailable": {"spglib": "spglib has no slab builder", "ase": "ASE surface uses a different task contract"},
    },
    "uff": {
        "title": "UFF energy",
        "input": "tests/materials/molecules/water.xyz",
        "description": "Evaluate the UFF energy of one water molecule.",
        "timed": "XYZ text to the UFF total energy",
        "references": ["openbabel"],
        "unavailable": {"pymatgen": "pymatgen has no UFF calculator", "ase": "ASE has no UFF calculator"},
    },
    "mof_build": {
        "title": "MOF build",
        "input": "pcu topology, Cu2 node, benzene linker",
        "description": "Assemble the pcu Cu-benzene framework with the PORMAKE-derived tables.",
        "timed": "topology, node and linker names to the built framework atom count",
        "references": [],
        "unavailable": {
            "pymatgen": "pymatgen has no MOF topology builder",
            "ase": "ASE has no MOF topology builder",
            "pormake": "the benchmark harness has no curated-name adapter; validation is Task 24.8.6",
        },
    },
    "neutron": {
        "title": "Neutron powder pattern",
        "input": "tests/corpus/simple/Si.cif, wavelength 1.54 A, 5-120 deg",
        "description": "Calculate the neutron powder reflection positions and intensities.",
        "timed": "CIF text to the reflection/peak list",
        "references": ["pymatgen"],
        "unavailable": {"spglib": "spglib has no powder calculator", "ase": "ASE has no powder calculator"},
    },
    "nanotube": {
        "title": "Nanotube builder",
        "input": "(5,5) single-walled nanotube, one repeat",
        "description": "Construct a chiral nanotube and return its atom count.",
        "timed": "builder arguments to the atom count",
        "references": ["ase"],
        "unavailable": {"pymatgen": "pymatgen has no nanotube builder", "spglib": "spglib has no builder"},
    },
    "engine_parse": {
        "title": "VASP output parser",
        "input": "crates/xtalforge-engines/tests/fixtures/engines/vasp/vasprun.xml",
        "description": "Parse ionic energies and structure from a VASP vasprun.xml.",
        "timed": "XML text to the parsed result summary",
        "references": [],
        "unavailable": {
            "pymatgen": "pymatgen's Vasprun rejects the minimal fixture schema",
            "ase": "ASE has no vasprun.xml reader",
        },
    },
    "soap": {
        "title": "SOAP descriptor",
        "input": "tests/corpus/simple/Si.cif, cutoff 4 A, n_max 2, l_max 1, sigma 0.5",
        "description": "Compute the per-atom SOAP power spectrum.",
        "timed": "CIF text to the descriptor rows and feature count",
        "references": ["dscribe"],
        "unavailable": {"spglib": "spglib has no descriptor", "pymatgen": "pymatgen has no SOAP implementation"},
    },
    "parse_once": {
        "title": "Structure handle reuse",
        "input": "tests/corpus/cod/MOF-5.cif parsed once, 20 summary+bonds calls",
        "description": "Parse one Structure handle and reuse it for repeated inspection.",
        "timed": "one parse plus twenty summary and bond-perception calls on the handle",
        "references": [],
        "unavailable": {
            "pymatgen": "pymatgen has no equivalent preparse handle benchmark contract",
            "ase": "ASE has no equivalent bond-perception API",
            "gemmi": "gemmi has no equivalent bond-perception API",
            "spglib": "spglib has no structure handle",
        },
    },
    "parse_once_text": {
        "title": "Text API reparsing",
        "input": "tests/corpus/cod/MOF-5.cif, 20 summary+bonds calls",
        "description": "Repeat the same inspection calls through the text API.",
        "timed": "twenty text-in summary and bond-perception calls (one parse each)",
        "references": [],
        "unavailable": {
            "pymatgen": "pymatgen has no equivalent preparse handle benchmark contract",
            "ase": "ASE has no equivalent bond-perception API",
            "gemmi": "gemmi has no equivalent bond-perception API",
            "spglib": "spglib has no structure handle",
        },
    },
}

REPETITIONS = {
    "matching": 5,
    "slab": 5,
    "uff": 5,
    "mof_build": 10,
    "neutron": 3,
    "nanotube": 10,
    "engine_parse": 10,
    "soap": 3,
    "parse_once": 7,
    "parse_once_text": 7,
}


def _libraries():
    try:
        import xtalforge as xf
    except Exception:
        xf = None
    try:
        from pymatgen.core import Structure
        from pymatgen.core.surface import SlabGenerator
        from pymatgen.analysis.diffraction.neutron import NDCalculator
        from pymatgen.io.cif import CifParser
        from pymatgen.analysis.structure_matcher import StructureMatcher
    except Exception:
        Structure = SlabGenerator = NDCalculator = CifParser = StructureMatcher = None
    try:
        from ase.build import nanotube as ase_nanotube
    except Exception:
        ase_nanotube = None
    try:
        from openbabel import openbabel as ob
    except Exception:
        ob = None
    try:
        from dscribe.descriptors import SOAP
    except Exception:
        SOAP = None
    return xf, Structure, SlabGenerator, NDCalculator, CifParser, StructureMatcher, ase_nanotube, ob, SOAP


def cases() -> list[Case]:
    xf, Structure, SlabGenerator, NDCalculator, CifParser, StructureMatcher, ase_nanotube, ob, SOAP = _libraries()
    result: list[Case] = []
    if xf is not None:
        def _xf_matching() -> dict:
            return {"matched": bool(xf.match_structures(SI_SOURCE, SI_SHIFTED, ltol=0.2, stol=0.3, angle_tol=5.0)["matched"])}

        def _xf_slab() -> dict:
            return {"atoms": xf.slab(SI_TEXT, 1, 0, 0, 1, 10.0)["n_atoms"]}

        def _xf_uff() -> dict:
            return {"atoms": 3, "energy_ev": round(xf.ff_energy(WATER_TEXT, format_hint="xyz"), 6)}

        def _xf_mof() -> dict:
            return {"atoms": xf.build_mof("pcu", "Cu2", "benzene")["n_atoms"]}

        def _xf_neutron() -> dict:
            return {"reflections": len(xf.neutron_powder(SI_TEXT, 1.54, 0.05)["reflections"])}

        def _xf_nanotube() -> dict:
            return {"atoms": xf.build_nanotube(5, 5, 1)["n_atoms"]}

        def _xf_engine_parse() -> dict:
            return {"steps": len(xf.engine_parse(VASPRUN_TEXT, "vasp-vasprun")["energies"])}

        def _xf_soap() -> dict:
            descriptor = xf.soap_descriptor(
                SI_TEXT, cutoff=4.0, n_max=2, l_max=1, sigma=0.5, average=False
            )
            return {
                "rows": len(descriptor["rows"]),
                "features": descriptor["n_features"],
            }

        def _xf_parse_once() -> dict:
            handle = xf.Structure(MOF5_TEXT)
            summary = handle.summary()
            bonds = handle.bonds()
            for _ in range(19):
                summary = handle.summary()
                bonds = handle.bonds()
            return {
                "atoms": summary["n_atoms"],
                "bonds": len(bonds),
                "calls": 20,
            }

        def _xf_parse_once_text() -> dict:
            summary = xf.read_cif(MOF5_TEXT)
            bonds = xf.bonds(MOF5_TEXT)
            for _ in range(19):
                summary = xf.read_cif(MOF5_TEXT)
                bonds = xf.bonds(MOF5_TEXT)
            return {
                "atoms": summary["n_atoms"],
                "bonds": len(bonds),
                "calls": 20,
            }

        result.extend([
            Case("matching", "xtalforge", _xf_matching, REPETITIONS["matching"]),
            Case("slab", "xtalforge", _xf_slab, REPETITIONS["slab"]),
            Case("uff", "xtalforge", _xf_uff, REPETITIONS["uff"]),
            Case("mof_build", "xtalforge", _xf_mof, REPETITIONS["mof_build"]),
            Case("neutron", "xtalforge", _xf_neutron, REPETITIONS["neutron"]),
            Case("nanotube", "xtalforge", _xf_nanotube, REPETITIONS["nanotube"]),
            Case("engine_parse", "xtalforge", _xf_engine_parse, REPETITIONS["engine_parse"]),
            Case("soap", "xtalforge", _xf_soap, REPETITIONS["soap"]),
            Case("parse_once", "xtalforge", _xf_parse_once, REPETITIONS["parse_once"]),
            Case("parse_once_text", "xtalforge", _xf_parse_once_text, REPETITIONS["parse_once_text"]),
        ])
    if StructureMatcher is not None and CifParser is not None:
        def _matching() -> dict:
            first = CifParser.from_str(SI_SOURCE).parse_structures(primitive=False)[0]
            second = CifParser.from_str(SI_SHIFTED).parse_structures(primitive=False)[0]
            return {"matched": bool(StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5).fit(first, second))}
        result.append(Case("matching", "pymatgen", _matching, REPETITIONS["matching"]))
    if SlabGenerator is not None and CifParser is not None:
        def _slab() -> dict:
            structure = CifParser.from_str(SI_TEXT).parse_structures(primitive=False)[0]
            slab = SlabGenerator(structure, (1, 0, 0), 8, 10, lll_reduce=False, center_slab=False).get_slab()
            return {"atoms": len(slab)}
        result.append(Case("slab", "pymatgen", _slab, REPETITIONS["slab"]))
    if NDCalculator is not None and CifParser is not None:
        def _neutron() -> dict:
            structure = CifParser.from_str(SI_TEXT).parse_structures(primitive=False)[0]
            pattern = NDCalculator(wavelength=1.54).get_pattern(structure, two_theta_range=(5, 120))
            return {"peaks": len(pattern.x)}
        result.append(Case("neutron", "pymatgen", _neutron, REPETITIONS["neutron"]))
    if ob is not None:
        def _uff() -> dict:
            conversion = ob.OBConversion()
            conversion.SetInFormat("xyz")
            molecule = ob.OBMol()
            conversion.ReadString(molecule, WATER_TEXT)
            forcefield = ob.OBForceField.FindForceField("UFF")
            forcefield.Setup(molecule)
            return {"atoms": molecule.NumAtoms(), "energy_kcal": round(forcefield.Energy(), 6)}
        result.append(Case("uff", "openbabel", _uff, REPETITIONS["uff"]))
    if ase_nanotube is not None:
        result.append(Case("nanotube", "ase", lambda: {"atoms": len(ase_nanotube(5, 5, length=1))}, REPETITIONS["nanotube"]))
    if SOAP is not None:
        def _soap() -> dict:
            from ase.io.cif import read_cif
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                atoms = read_cif(io.StringIO(SI_TEXT))
            descriptor = SOAP(species=["Si"], r_cut=4.0, n_max=2, l_max=1, sigma=0.5, periodic=True)
            values = descriptor.create(atoms)
            return {"rows": int(values.shape[0]), "features": int(values.shape[1])}
        result.append(Case("soap", "dscribe", _soap, REPETITIONS["soap"]))
    return result
