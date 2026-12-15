"""Engine input sets parsed by pymatgen/ASE and real QE/LAMMPS dry runs (Task 24.12.1)."""

from __future__ import annotations

import argparse
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import warnings
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import common  # noqa: E402

TOLERANCES = {"exit_code": 0.0, "relative": 1e-9}
STRUCTURE = "crates/xtalforge-engines/tests/fixtures/input-sets/raspa-framework.cif"


def close(first, second):
    return math.isclose(float(first), float(second), rel_tol=1e-9, abs_tol=1e-12)


def as_object(overrides):
    return overrides if isinstance(overrides, dict) else {}


def current_version(tool: str) -> str:
    with tempfile.TemporaryDirectory() as directory:
        result = subprocess.run(
            [tool, "-h"],
            cwd=directory,
            input="",
            capture_output=True,
            text=True,
            check=False,
        )
    text = result.stdout + result.stderr
    if tool.endswith("pw.x"):
        for line in text.splitlines():
            if "Program PWSCF" in line:
                return line.split("v.")[-1].split()[0]
    if tool.endswith("lmp"):
        first = text.splitlines()[0] if text.splitlines() else "lammps"
        return first.replace("LAMMPS", "").strip().strip("()")
    return "unknown"


def find_tool(name: str) -> str:
    path = shutil.which(name)
    if path is None:
        raise SystemExit(f"{name} is required to generate the engine-input fixture")
    return path


def find_sssp(pw_x: str) -> Path:
    override = os.environ.get("XTALFORGE_SSSP_DIR")
    candidates = []
    if override:
        candidates.append(Path(override))
    candidates.append(Path(pw_x).resolve().parent.parent / "share" / "sssp")
    for candidate in candidates:
        if candidate.is_dir():
            return candidate
    raise SystemExit("SSSP pseudopotential directory not found; set XTALFORGE_SSSP_DIR")


def files_json(result):
    return [{"name": file["name"], "text": file["text"]} for file in result["files"]]


def file_text(result, name):
    for file in result["files"]:
        if file["name"] == name:
            return file["text"]
    raise KeyError(name)


def structure_reference():
    import ase.io
    from pymatgen.io.ase import AseAtomsAdaptor
    import xtalforge

    path = common.ROOT / STRUCTURE
    atoms = ase.io.read(path)
    pymatgen = AseAtomsAdaptor.get_structure(atoms)
    summary = xtalforge.read_structure(path.read_text(), "cif")
    return atoms, pymatgen, summary


def vasp_case(preset, overrides, atoms, pymatgen):
    import xtalforge
    from pymatgen.io.vasp import Incar, Kpoints, Poscar
    from pymatgen.io.vasp.sets import MPRelaxSet, MPStaticSet

    result = xtalforge.engine_input_set(
        (common.ROOT / STRUCTURE).read_text(), preset, overrides or None
    )
    incar_text = file_text(result, "INCAR")
    kpoints_text = file_text(result, "KPOINTS")
    poscar_text = file_text(result, "POSCAR")
    incar = Incar.from_str(incar_text)
    kpoints = Kpoints.from_str(kpoints_text)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        poscar = Poscar.from_str(poscar_text)
    checks = []
    assert poscar.site_symbols == list(atoms.get_chemical_symbols())
    assert close(poscar.structure.lattice.a, atoms.cell.cellpar()[0])
    assert close(poscar.structure.lattice.b, atoms.cell.cellpar()[1])
    assert close(poscar.structure.lattice.c, atoms.cell.cellpar()[2])
    expected_frac = atoms.get_scaled_positions()
    for actual, expected in zip(poscar.structure.frac_coords, expected_frac):
        assert all(close(a, e) for a, e in zip(actual, expected))
    potcar = [
        line.strip()
        for line in file_text(result, "POTCAR.spec").splitlines()
        if line.strip() and not line.startswith("#")
    ]
    assert potcar == ["PAW_PBE Na_pv", "PAW_PBE Cl"]
    expected_mesh = overrides.get("kpoints", {}).get("mesh") if overrides else None
    if expected_mesh:
        assert tuple(kpoints.kpts[0]) == tuple(expected_mesh)
    for key in ("ISIF", "NSW", "IBRION", "ENCUT", "PREC", "LREAL", "ISPIN", "LORBIT"):
        if key in incar:
            checks.append({"file": "INCAR", "contains": f"{key} = "})
    reference = None
    if overrides is None:
        reference_set = MPRelaxSet(pymatgen) if preset == "vasp/relax" else MPStaticSet(pymatgen)
        ref_incar = dict(reference_set.incar)
        generated = dict(incar)
        matching = {}
        different = {}
        for key in sorted(set(generated) & set(ref_incar)):
            left = generated[key]
            right = ref_incar[key]
            same = False
            if isinstance(left, (int, float)) and isinstance(right, (int, float)):
                same = close(left, right)
            else:
                same = str(left).strip().lower() == str(right).strip().lower()
            if same:
                matching[key] = left if isinstance(left, (str, int, float, bool)) else str(left)
            else:
                different[key] = {"xtalforge": str(left), "pymatgen": str(right)}
        extra = sorted(set(generated) - set(ref_incar))
        if preset == "vasp/relax":
            assert {"ENCUT", "IBRION", "ISIF", "ISPIN", "LORBIT", "LWAVE", "NELM", "PREC", "SIGMA"} <= set(matching)
            assert {"ALGO", "EDIFF", "ISMEAR", "NSW", "MAGMOM"} <= set(different)
        else:
            assert {"ISPIN", "LCHARG", "LORBIT", "NELM", "NSW", "PREC", "SIGMA"} <= set(matching)
            assert {"ALGO", "EDIFF", "ENCUT", "ISMEAR", "LREAL", "LWAVE", "MAGMOM"} <= set(different)
        reference = {
            "set": reference_set.__class__.__name__,
            "matching_keys": matching,
            "different_keys": different,
            "extra_keys": extra,
            "pymatgen_kpoints": [int(value) for value in reference_set.kpoints.kpts[0]],
        }
        if preset == "vasp/relax":
            assert incar["ISIF"] == 3 and incar["NSW"] == 100
        else:
            assert incar["NSW"] == 0 and incar["LCHARG"] is True
    if overrides:
        assert incar["ENCUT"] == overrides["encut"]
        assert int(incar["NCORE"]) == overrides["incar"]["NCORE"]
        checks.append({"file": "INCAR", "contains": "ENCUT = 600"})
        checks.append({"file": "INCAR", "contains": "NCORE = 4"})
    elif preset == "vasp/static":
        checks.append({"file": "INCAR", "contains": "ENCUT = 600"})
    else:
        checks.append({"file": "INCAR", "contains": "ENCUT = 520"})
    return {
        "kind": "vasp",
        "name": f"{preset}" + ("-override" if overrides else ""),
        "preset": preset,
        "overrides": overrides or {},
        "files": files_json(result),
        "checks": checks,
        "vasp_reference": reference,
    }


def qe_case(preset, overrides, atoms, pw_x, sssp_root, dry_run):
    import xtalforge
    from ase.io import espresso
    from pymatgen.io.pwscf import PWInput

    result = xtalforge.engine_input_set(
        (common.ROOT / STRUCTURE).read_text(), preset, overrides or None
    )
    text = file_text(result, "pw.in")
    parsed = PWInput.from_str(text)
    assert parsed.structure.composition.reduced_formula == "NaCl"
    assert all(close(a, b) for a, b in zip(parsed.structure.lattice.abc, atoms.cell.cellpar()[:3]))
    expected_calc = preset.split("/")[1]
    if expected_calc not in ("scf", "relax", "vc-relax", "nscf", "bands"):
        expected_calc = expected_calc.replace("-", "")
    assert parsed.sections["control"]["calculation"] == expected_calc
    if overrides:
        assert close(parsed.sections["system"]["ecutwfc"], overrides["ecutwfc"])
        assert tuple(parsed.kpoints_grid) == tuple(overrides["kpoints"]["mesh"])
        for element, pseudo in overrides["pseudopotentials"].items():
            assert parsed.pseudo[element] == pseudo
    checks = [
        {"file": "pw.in", "contains": f"calculation = '{expected_calc}'"},
        {"file": "pw.in", "contains": "ATOMIC_POSITIONS crystal"},
    ]
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / "pw.in").write_text(text)
        ase_atoms = espresso.read_espresso_in(str(work / "pw.in"))
        assert list(ase_atoms.get_chemical_symbols()) == list(atoms.get_chemical_symbols())
        assert all(
            close(a, b) for a, b in zip(ase_atoms.cell.cellpar(), atoms.cell.cellpar())
        )
        run = None
        if dry_run:
            pseudo_dir = work / "pseudo"
            pseudo_dir.mkdir()
            for pseudo in parsed.pseudo.values():
                source = sssp_root / "precision" / pseudo
                if not source.is_file():
                    raise SystemExit(f"SSSP pseudopotential missing: {source}")
                shutil.copy(source, pseudo_dir / pseudo)
            dry = text.replace("&CONTROL\n", "&CONTROL\n  nstep = 0\n", 1)
            (work / "pw.in").write_text(dry)
            env = dict(os.environ)
            env["OMP_NUM_THREADS"] = "1"
            completed = subprocess.run(
                [pw_x, "-in", "pw.in"],
                cwd=work,
                capture_output=True,
                text=True,
                env=env,
                timeout=60,
                check=False,
            )
            output = completed.stdout + completed.stderr
            done = completed.returncode == 0 and "JOB DONE." in output
            assert done, output[-1000:]
            run = {"tool": "pw.x", "exit": completed.returncode, "job_done": done, "nstep": 0}
    return {
        "kind": "qe",
        "name": preset + ("-dry-run" if dry_run else ""),
        "preset": preset,
        "overrides": overrides or {},
        "files": files_json(result),
        "checks": checks,
        "dry_run": run,
    }


def cp2k_case(preset, overrides, atoms):
    import xtalforge
    from pymatgen.io.cp2k.inputs import Cp2kInput

    result = xtalforge.engine_input_set(
        (common.ROOT / STRUCTURE).read_text(), preset, overrides or None
    )
    text = file_text(result, "cp2k.inp")
    parsed = Cp2kInput.from_str(text)
    run_type = preset.split("/")[1]
    expected = {"geo-opt": "GEO_OPT", "mof-geo-opt": "GEO_OPT", "single-point": "ENERGY"}[run_type]
    assert parsed.get_section("GLOBAL").get_keyword("RUN_TYPE").values == (expected,)
    force = parsed.get_section("FORCE_EVAL")
    assert force.get_keyword("METHOD").values == ("Quickstep",)
    dft = force.get_section("DFT")
    cutoff = dft.get_section("MGRID").get_keyword("CUTOFF").values[0]
    if overrides and "cutoff" in overrides:
        assert close(cutoff, overrides["cutoff"])
    basis = dft.get_section("XC").get_section("VDW_POTENTIAL").get_section("PAIR_POTENTIAL")
    assert basis.get_keyword("TYPE").values == ("DFTD3",)
    subsys = force.get_section("SUBSYS")
    assert all(close(a, b) for a, b in zip(subsys.get_section("CELL").get_keyword("ABC").values, atoms.cell.cellpar()[:3]))
    coord = subsys.get_section("COORD").get_str()
    for symbol in atoms.get_chemical_symbols():
        assert symbol in coord
    for symbol in ("Na", "Cl"):
        kind = subsys.get_section(f"KIND {symbol}")
        assert kind.get_keyword("BASIS_SET").values == ("DZVP-MOLOPT-SR-GTH",)
    assert subsys.get_section("KIND Na").get_keyword("POTENTIAL").values == ("GTH-PBE-q9",)
    assert subsys.get_section("KIND Cl").get_keyword("POTENTIAL").values == ("GTH-PBE-q7",)
    if expected == "GEO_OPT":
        motion = parsed.get_section("MOTION").get_section("GEO_OPT")
        assert motion.get_keyword("OPTIMIZER").values == ("BFGS",)
        max_iter = motion.get_keyword("MAX_ITER").values[0]
        if overrides and "max_iter" in overrides:
            assert max_iter == overrides["max_iter"]
    checks = [
        {"file": "cp2k.inp", "contains": f"RUN_TYPE {expected}"},
        {"file": "cp2k.inp", "contains": "TYPE DFTD3"},
        {"file": "cp2k.inp", "contains": "BASIS_SET DZVP-MOLOPT-SR-GTH"},
    ]
    return {
        "kind": "cp2k",
        "name": preset,
        "preset": preset,
        "overrides": overrides or {},
        "files": files_json(result),
        "checks": checks,
    }


def lammps_case(preset, overrides, atoms, lmp):
    import xtalforge
    from ase.io.lammpsdata import read_lammps_data
    from pymatgen.io.lammps.data import LammpsData

    result = xtalforge.engine_input_set(
        (common.ROOT / STRUCTURE).read_text(), preset, overrides or None
    )
    data_text = file_text(result, "system.data")
    input_text = file_text(result, "input.lammps")
    with tempfile.TemporaryDirectory() as directory:
        work = Path(directory)
        (work / "system.data").write_text(data_text)
        (work / "input.lammps").write_text(input_text)
        parsed_data = LammpsData.from_file(work / "system.data", atom_style="full")
        assert len(parsed_data.atoms) == len(atoms)
        ase_data = read_lammps_data(str(work / "system.data"), atom_style="full")
        assert list(ase_data.get_chemical_symbols()) == list(atoms.get_chemical_symbols())
        assert all(close(a, b) for a, b in zip(ase_data.cell.cellpar(), atoms.cell.cellpar()))
        completed = subprocess.run(
            [lmp, "-in", "input.lammps", "-log", "none"],
            cwd=work,
            capture_output=True,
            text=True,
            timeout=60,
            check=False,
        )
        output = completed.stdout + completed.stderr
        done = completed.returncode == 0 and "Reading data file" in output
        assert done, output[-1000:]
    checks = [
        {"file": "input.lammps", "contains": "read_data system.data"},
        {"file": "input.lammps", "contains": "pair_style lj/cut 12.0000"},
        {"file": "input.lammps", "contains": "run 0"},
    ]
    return {
        "kind": "lammps",
        "name": preset + "-dry-run",
        "preset": preset,
        "overrides": overrides,
        "files": files_json(result),
        "checks": checks,
        "dry_run": {"tool": "lmp", "exit": completed.returncode, "job_done": done},
    }


def gulp_case(preset, atoms):
    import xtalforge

    result = xtalforge.engine_input_set(
        (common.ROOT / STRUCTURE).read_text(), preset, None
    )
    text = file_text(result, "gulp.gin")
    lines = [line.strip() for line in text.splitlines() if line.strip()]
    assert "opti" in lines[1] or any(line.startswith("opti") for line in lines)
    if preset == "gulp/lattice-relax":
        assert any(line.startswith("opti conp") for line in lines)
    vectors_index = lines.index("vectors")
    matrix = [[float(value) for value in lines[vectors_index + row + 1].split()] for row in range(3)]
    for actual_row, expected_row in zip(matrix, atoms.cell.array):
        assert all(close(a, e) for a, e in zip(actual_row, expected_row))
    fractional = lines.index("fractional")
    species = lines.index("species")
    atoms_lines = lines[fractional + 1 : species]
    assert len(atoms_lines) == len(atoms)
    for line, symbol, expected in zip(atoms_lines, atoms.get_chemical_symbols(), atoms.get_scaled_positions()):
        fields = line.split()
        assert fields[0] == symbol
        assert all(close(a, e) for a, e in zip(fields[1:4], expected))
    assert "uff" in lines
    checks = [
        {"file": "gulp.gin", "contains": "vectors"},
        {"file": "gulp.gin", "contains": "fractional"},
        {"file": "gulp.gin", "contains": "uff"},
    ]
    if preset == "gulp/lattice-relax":
        checks.append({"file": "gulp.gin", "contains": "opti conp"})
    return {
        "kind": "gulp",
        "name": preset,
        "preset": preset,
        "overrides": {},
        "files": files_json(result),
        "checks": checks,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_check_argument(parser)
    arguments = parser.parse_args()
    import xtalforge

    atoms, pymatgen, _ = structure_reference()
    pw_x = find_tool("pw.x")
    lmp = find_tool("lmp")
    sssp_root = find_sssp(pw_x)
    qe_overrides = {
        "ecutwfc": 45.0,
        "ecutrho": 360.0,
        "kpoints": {"mode": "mesh", "mesh": [2, 2, 2]},
        "pseudopotentials": {
            "Na": "Na_ONCV_PBE-1.0.oncvpsp.upf",
            "Cl": "Cl.pbe-n-rrkjus_psl.1.0.0.UPF",
        },
    }
    cases = [
        vasp_case("vasp/relax", None, atoms, pymatgen),
        vasp_case("vasp/static", None, atoms, pymatgen),
        vasp_case(
            "vasp/relax",
            {"encut": 600.0, "kpoints": {"mode": "mesh", "mesh": [3, 4, 5]}, "incar": {"NCORE": 4}},
            atoms,
            pymatgen,
        ),
        qe_case("qe/scf", qe_overrides, atoms, pw_x, sssp_root, True),
    ]
    for preset in ("qe/relax", "qe/vc-relax", "qe/nscf", "qe/bands"):
        cases.append(qe_case(preset, None, atoms, pw_x, sssp_root, False))
    cases.append(cp2k_case("cp2k/geo-opt", {"cutoff": 500.0, "max_iter": 50}, atoms))
    cases.append(cp2k_case("cp2k/mof-geo-opt", None, atoms))
    cases.append(cp2k_case("cp2k/single-point", None, atoms))
    cases.append(lammps_case("lammps/uff", {"mode": "run", "steps": 0}, atoms, lmp))
    cases.append(lammps_case("lammps/uff4mof", {"mode": "run", "steps": 0}, atoms, lmp))
    cases.append(gulp_case("gulp/relax", atoms))
    cases.append(gulp_case("gulp/lattice-relax", atoms))
    tool_versions = common.versions("ase", "pymatgen", "xtalforge")
    tool_versions["qe"] = current_version(pw_x)
    tool_versions["lammps"] = current_version(lmp)
    meta = Path(pw_x).resolve().parent.parent / "conda-meta"
    versions = sorted(meta.glob("sssp-*.json"))
    if versions:
        tool_versions["sssp"] = json.loads(versions[0].read_text())["version"]
    document = common.envelope(
        generator="scripts/reference/materials/engine_inputs.py",
        command="python scripts/reference/materials/engine_inputs.py",
        inputs=[common.ROOT / STRUCTURE],
        tool_versions=tool_versions,
        tolerances=TOLERANCES,
        cases=cases,
    )
    return common.finish("materials", "engine_inputs", document, check=arguments.check)


if __name__ == "__main__":
    raise SystemExit(main())
