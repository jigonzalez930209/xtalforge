from typing import Callable, Final
class XtalforgeError(Exception):
    """Base class for every xtalforge error.

    ``args`` carries the stable error code first and the human-readable
    message second, for example ``("invalid_input", "invalid input: ...")``.
    """

class InputError(XtalforgeError):
    """A geometry or value does not satisfy the API preconditions."""

StructureDict = dict[str, object]

BondDict = dict[str, object]
GroupDict = dict[str, object]
NeighborDict = dict[str, object]

from ._object_api import (
    Lattice as Lattice,
    OptimizeResult as OptimizeResult,
    P1Cell as P1Cell,
    PorosityReport as PorosityReport,
    PxrdPattern as PxrdPattern,
    Site as Site,
    Structure as Structure,
    SymmetryDataset as SymmetryDataset,
)
from ._agent_session import AgentSession as AgentSession
from .workflow import Workflow as Workflow
from .dataset import Dataset as Dataset
from ._ml import MlCalculator as MlCalculator
from ._phase20 import *
from ._phase21 import *
from ._phase19 import (
    magnetic_orderings as magnetic_orderings,
    disorder_groups as disorder_groups,
    derivative_structures as derivative_structures,
    neutron_powder as neutron_powder,
    magnetic_powder as magnetic_powder,
    electron_diffraction as electron_diffraction,
    raman_powder_average as raman_powder_average,
    born_diagonal_average as born_diagonal_average,
)
from ._engines import (
    engine_bands as engine_bands,
    engine_dos as engine_dos,
    engine_failures as engine_failures,
    engine_input_set as engine_input_set,
    engine_parse as engine_parse,
    engine_presets as engine_presets,
    engine_script as engine_script,
)
from ._mof import (
    mof_check as mof_check,
    mof_solvent_remove as mof_solvent_remove,
    mof_disorder as mof_disorder,
    mof_charge_balance as mof_charge_balance,
    mof_deconstruct as mof_deconstruct,
    mof_mofid as mof_mofid,
    mof_open_metal_sites as mof_open_metal_sites,
    mof_descriptors as mof_descriptors,
    mof_pores as mof_pores,
    mof_guests as mof_guests,
    mof_forcefield as mof_forcefield,
    mof_widom as mof_widom,
    mof_gcmc as mof_gcmc,
    mof_energy_grid as mof_energy_grid,
    mof_raspa as mof_raspa,
    mof_functionalize as mof_functionalize,
    mof_defects as mof_defects,
    mof_interpenetrate as mof_interpenetrate,
    mof_stack_layers as mof_stack_layers,
    mof_mixed as mof_mixed,
    mof_fetch_database as mof_fetch_database,
    mof_read_database as mof_read_database,
    mof_screen as mof_screen,
    mof_deduplicate as mof_deduplicate,
)
from ._builders import (
    build_graphene as build_graphene,
    build_nanotube as build_nanotube,
    build_c60 as build_c60,
    build_c20 as build_c20,
    twist as twist,
    ribbon as ribbon,
    build_ztc as build_ztc,
    build_schwarzite as build_schwarzite,
    build_carbon as build_carbon,
    build_polymer as build_polymer,
)

__version__: Final[str]

from ._phase9 import *  # noqa: F403
from .adapters import AseCalculator as AseCalculator

def get_symmetry_dataset(
    structure: Structure | str, symprec: float = 1e-5
) -> dict[str, object]: ...
def version() -> str: ...
def set_threads(threads: int) -> bool: ...
def error_category(code: str) -> str: ...
def deprecation_warning(name: str, replacement: str) -> None: ...
def read(path: str) -> StructureDict: ...
def write(path: str, text: str, format_hint: str = "") -> dict[str, object]: ...
def molecule_from_smiles(smiles: str, seed: int = 7, iterations: int = 1500, hydrogens: bool = False) -> StructureDict: ...
def sketch_roundtrip(smiles: str) -> str: ...
def fragment_library() -> list[dict[str, object]]: ...
def fragment_names() -> list[str]: ...
def fragment_structure(name: str, seed: int = 7, iterations: int = 1500) -> StructureDict: ...
def substitute_structure(text: str, index: int, element: str, format_hint: str | None = None) -> StructureDict: ...
def place_guest_structure(host: str, guest: list[tuple[str, list[float]]], offset: tuple[float, float, float] = (0.0, 0.0, 0.0), clearance: float = 1.0, format_hint: str | None = None) -> StructureDict: ...

def agent_capabilities() -> str:
    """Runtime capability report as JSON."""

def agent_verbs() -> str:
    """The verb catalogue as JSON."""

def agent_run(script_json: str) -> str:
    """Runs a JSON script against a fresh session and returns the answers."""

def ml_backends() -> str:
    """Availability and versions of torch, ase, mace, orb_models and mattersim as JSON."""

class Plugins:
    def __init__(self) -> None: ...
    def register_module(self, name: str, callable: Callable[[str], str]) -> None: ...
    def register_calculator(self, name: str, callable: Callable[[str], str]) -> None: ...
    def register_format(self, name: str, extensions: list[str], reader: Callable[[str], str], writer: Callable[[str], str] | None = None) -> None: ...
    def names_json(self) -> str: ...
    def run_module(self, name: str, parameters_json: str) -> str: ...
    def calculator_energy(self, name: str, structure_json: str) -> str: ...
    def read_format(self, name: str, text: str) -> str: ...
    def write_format(self, name: str, structure_json: str) -> str: ...


def element_info(input: str | int) -> dict[str, object]: ...
def lattice_info(
    a: float,
    b: float,
    c: float,
    alpha: float,
    beta: float,
    gamma: float,
) -> dict[str, object]: ...
def lattice_minimum_image(
    a: float,
    b: float,
    c: float,
    alpha: float,
    beta: float,
    gamma: float,
    delta: list[float],
) -> dict[str, object]: ...
def limits_bounds(profile: str, budget: str) -> tuple[int, int | None]: ...
def limits_check(profile: str, budget: str, estimate: int) -> dict[str, object]: ...
def structure_info(text: str) -> dict[str, object]: ...
def cell_volume(
    a: float,
    b: float,
    c: float,
    alpha: float,
    beta: float,
    gamma: float,
) -> float: ...
def read_structure(text: str, format_hint: str = "") -> StructureDict: ...
def read_cif(text: str) -> StructureDict: ...
def supercell(
    text: str,
    na: int,
    nb: int,
    nc: int,
    format_hint: str | None = None,
) -> StructureDict: ...
def slab(
    text: str,
    h: int,
    k: int,
    l: int,
    layers: int,
    vacuum: float,
    format_hint: str | None = None,
) -> StructureDict: ...
def bonds(text: str, format_hint: str | None = None) -> list[BondDict]: ...
def rings(
    text: str,
    max_size: int,
    format_hint: str | None = None,
) -> list[list[int]]: ...
def ring_paths(
    text: str,
    max_size: int,
    format_hint: str | None = None,
) -> list[list[tuple[int, tuple[int, int, int]]]]: ...
def groups(text: str, format_hint: str | None = None) -> list[GroupDict]: ...
def neighbors(
    text: str,
    cutoff: float,
    format_hint: str | None = None,
) -> list[NeighborDict]: ...
def distance(
    text: str,
    i: int,
    j: int,
    format_hint: str | None = None,
) -> float: ...
def angle(
    text: str,
    i: int,
    j: int,
    k: int,
    format_hint: str | None = None,
) -> float: ...
def torsion(
    text: str,
    i: int,
    j: int,
    k: int,
    l: int,
    format_hint: str | None = None,
) -> float: ...

def detect_symmetry(
    text: str,
    format_hint: str | None = None,
    symprec: float = 1e-3,
    angle_tolerance: float | None = None,
    hall_number: int | None = None,
) -> dict[str, object]: ...

def asymmetrize(
    text: str,
    format_hint: str | None = None,
    symprec: float = 1e-3,
) -> StructureDict: ...
def to_p1(text: str, format_hint: str | None = None) -> StructureDict: ...
def set_space_group(
    text: str,
    symbol: str,
    mode: str = "reinterpret",
    format_hint: str | None = None,
) -> StructureDict: ...

def subgroups(hall_number: int, epsilon: float = 1e-5) -> list[dict[str, object]]: ...
def lower_to_subgroup(
    text: str,
    subgroup: int,
    tolerance: float = 0.5,
    format_hint: str | None = None,
) -> StructureDict: ...

def standardize(
    text: str,
    symprec: float = 1e-3,
    format_hint: str | None = None,
) -> StructureDict: ...
def primitive_cell(
    text: str,
    symprec: float = 1e-3,
    format_hint: str | None = None,
) -> StructureDict: ...
def reduce_structure(
    text: str,
    algorithm: str = "niggli",
    format_hint: str | None = None,
) -> StructureDict: ...
def wyckoff_assignments(
    text: str,
    symprec: float = 1e-3,
    format_hint: str | None = None,
) -> list[dict[str, object]]: ...
def brillouin_zone(text: str, format_hint: str | None = None) -> dict[str, object]: ...
def tolerance_ladder(
    text: str,
    format_hint: str | None = None,
) -> list[dict[str, object]]: ...
def diagnose(
    text: str,
    symbol: str,
    format_hint: str | None = None,
) -> dict[str, object]: ...

def detect_layer_symmetry(
    text: str,
    symprec: float = 1e-3,
    format_hint: str | None = None,
) -> dict[str, object]: ...

def detect_magnetic_symmetry(
    text: str,
    symprec: float = 1e-3,
    format_hint: str | None = None,
) -> dict[str, object]: ...

def change_setting(
    text: str,
    hall_number: int,
    format_hint: str | None = None,
) -> StructureDict: ...

def band_path(text: str, format_hint: str | None = None) -> dict[str, object]: ...

def spacegroup(symbol: str) -> dict[str, object]: ...

def molecular_point_group(
    text: str,
    tolerance: float = 1e-3,
    format_hint: str | None = None,
) -> dict[str, object]: ...

def scene_summary(
    text: str,
    style: str = "ball-stick",
    scale: float = 1.0,
    format_hint: str | None = None,
) -> dict[str, object]: ...
def scene_data(text: str, style: str = "ball-stick", scale: float = 1.0,
               format_hint: str | None = None) -> dict[str, object]: ...
def mesh_stl(
    text: str,
    style: str = "ball-stick",
    scale: float = 1.0,
    format_hint: str | None = None,
) -> str: ...

def mesh_obj(text: str, style: str = "ball-stick", scale: float = 1.0, format_hint: str | None = None) -> str: ...
def mesh_gltf(text: str, style: str = "ball-stick", scale: float = 1.0, format_hint: str | None = None) -> str: ...

def pxrd(
    text: str,
    radiation: str = "cu-ka",
    max_two_theta: float = 80.0,
    step: float = 0.02,
    format_hint: str | None = None,
    threads: int | None = None,
) -> dict[str, object]: ...

class Document:
    def __init__(self, text: str, format_hint: str | None = None) -> None: ...
    def move_sites(self, sites: list[int], delta: list[float]) -> None: ...
    def set_element(self, site: int, element: str) -> None: ...
    def set_charges(self, charges: list[float]) -> None: ...
    def interpenetrate(self, shift: list[float]) -> None: ...
    def undo(self) -> bool: ...
    def redo(self) -> bool: ...
    can_undo: bool
    can_redo: bool
    dirty: bool
    history: list[str]
    def to_cif(self) -> str: ...
    def to_json(self) -> str: ...
    def summary(self) -> StructureDict: ...

def param_schema(name: str) -> dict[str, object]: ...
def project_pack(text: str, format_hint: str | None = None) -> bytes: ...
def project_read(bytes: bytes) -> StructureDict: ...
def workspace_open(path: str) -> str: ...
def workspace_write_run(path: str, record_json: str) -> str: ...
def workspace_runs(path: str) -> list[str]: ...
def workspace_read_run(path: str, id: str) -> str: ...
def workspace_archive(records_json: str) -> bytes: ...
def workspace_read_archive(bytes: bytes) -> list[str]: ...

def ff_energy(text: str, format_hint: str | None = None, engine: str = "uff") -> float: ...
def ff_optimize(
    text: str,
    minimizer: str = "fire",
    max_steps: int = 500,
    force_tolerance: float = 0.05,
    cell: bool = False,
    format_hint: str | None = None,
    engine: str = "uff",
    progress: object | None = None,
) -> StructureDict: ...
def ff_charges(
    text: str,
    method: str = "qeq",
    total_charge: float = 0.0,
    format_hint: str | None = None,
) -> dict[str, object]: ...
def ff_vibrations(text: str, step: float = 0.005, format_hint: str | None = None, engine: str = "uff") -> dict[str, object]: ...
def ff_ir(text: str, fwhm: float = 10.0, format_hint: str | None = None, engine: str = "uff") -> dict[str, object]: ...
def ff_selection_rules(text: str, tolerance: float = 0.1, format_hint: str | None = None, engine: str = "uff") -> dict[str, object]: ...
def ff_thermo(
    text: str,
    temperature: float = 298.15,
    pressure: float = 1.0,
    format_hint: str | None = None,
    engine: str = "uff",
) -> dict[str, object]: ...
def ff_types(text: str, format_hint: str | None = None) -> list[dict[str, object]]: ...


def porosity(
    text: str,
    spacing: float = 0.35,
    probe: float = 1.2,
    format_hint: str | None = None,
    progress: object | None = None,
) -> dict[str, object]: ...
def zeo_parse(text: str) -> dict[str, object]: ...
def zeo_run(
    text: str,
    probe: float = 1.2,
    samples: int = 1000,
    format_hint: str | None = None,
) -> dict[str, object]: ...
def net_invariants(text: str, tolerance: float = 0.01) -> list[dict[str, object]]: ...
def net_overlay(text: str, tolerance: float = 0.01) -> dict[str, object]: ...
def rcsr_names() -> list[str]: ...
def add_hydrogens(
    text: str,
    distance: float = 1.09,
    format_hint: str | None = None,
) -> StructureDict: ...

def ff_prepare(
    text: str,
    minimize: bool = True,
    charges: bool = True,
    ewald: bool = False,
    vibrations: bool = False,
    format_hint: str | None = None,
    merge_duplicates: bool = False,
    order_disorder: bool = False,
    remove_solvent: bool = False,
    check_charge_balance: bool = False,
    hydrogens: bool = False,
    check_close_contacts: bool = False,
    engine: str = "uff",
) -> dict[str, object]: ...

def mof_topologies() -> list[dict[str, object]]: ...
def mof_blocks() -> list[dict[str, object]]: ...
def build_mof(topology: str, node: str, linker: str) -> StructureDict: ...

def powder_automatic(
    text: str,
    pattern_text: str,
    format_hint: str | None = None,
    progress: object | None = None,
) -> dict[str, object]: ...
def powder_index(
    pattern_text: str,
    wavelength: float = 1.54184,
    max_index: int = 3,
    tolerance: float = 0.05,
    background: bool = False,
    refine: bool = False,
) -> dict[str, object]: ...
def powder_index_agreement(
    pattern_text: str,
    wavelength: float = 1.54184,
    max_index: int = 3,
    tolerance: float = 0.05,
    relative_tolerance: float = 0.01,
    background: bool = False,
    refine: bool = False,
) -> dict[str, object]: ...
def powder_pawley(
    text: str,
    pattern_text: str,
    format_hint: str | None = None,
    refine_cell: bool = True,
    refine_zero: bool = True,
    refine_size: bool = False,
    refine_strain: bool = False,
    profile: str = "pseudo_voigt",
    progress: object | None = None,
) -> dict[str, object]: ...
def powder_lebail(
    text: str,
    pattern_text: str,
    format_hint: str | None = None,
    progress: object | None = None,
) -> dict[str, object]: ...
def powder_refine(
    text: str,
    pattern_text: str,
    refine_positions: bool = True,
    refine_adps: bool = False,
    refine_occupancies: bool = False,
    refine_zero: bool = False,
    refine_cell: bool = False,
    refine_width: bool = False,
    refine_texture: bool = False,
    texture_axis: tuple[float, float, float] = (0.0, 0.0, 1.0),
    doublet: bool = False,
    format_hint: str | None = None,
    progress: object | None = None,
) -> dict[str, object]: ...
def powder_cells(number: int) -> dict[str, object]: ...
def powder_supported_groups() -> list[int]: ...
def rietx() -> dict[str, object]: ...

def provenance(text: str) -> dict[str, object] | None: ...

from .widget import StructureWidget as StructureWidget
