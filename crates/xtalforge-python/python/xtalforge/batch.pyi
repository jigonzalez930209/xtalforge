from . import PxrdPattern, StructureDict, SymmetryDataset

def read(paths: list[str], threads: int | None = None) -> list[StructureDict]: ...
def detect_symmetry(
    texts: list[str],
    symprec: float = 0.001,
    format_hint: str | None = None,
    angle_tolerance: float | None = None,
    hall_number: int | None = None,
    threads: int | None = None,
) -> list[SymmetryDataset]: ...
def pxrd(
    texts: list[str],
    radiation: str = "cu-ka",
    max_two_theta: float = 80.0,
    step: float = 0.02,
    format_hint: str | None = None,
    threads: int | None = None,
) -> list[PxrdPattern]: ...
