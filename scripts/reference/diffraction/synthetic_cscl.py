"""Generate the synthetic CsCl patterns used by the Le Bail/Pawley fixture
(Task 24.5.14).

The patterns are pure synthetic Cu K-alpha data for the Pm-3m CsCl model in
``tests/reference/diffraction/cscl.cif`` (a = 4.0 Angstrom starting cell):
Gaussian lines with area-normalised intensities taken from xtalforge's PXRD
reflection list, a seeded Gaussian noise draw and a third XYE column equal to
sqrt(observed) so the GSAS-II and xtalforge point weights coincide.  The
Le Bail pattern has a constant background of 2 counts and no displacement;
the Pawley pattern has a linear background, a true zero shift of +0.03 degree
and a true cell of 4.006 Angstrom against the 4.0 Angstrom starting cell.

Run without arguments to write both files, or with ``--check`` to verify the
committed bytes.
"""

from __future__ import annotations

import argparse
import math
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT / "tests" / "reference" / "diffraction"
LAMBDA = 1.541_84
FWHM = 1.0
START = 10.0
STOP = 70.0
STEP = 0.02
LN_2 = math.log(2.0)

# xtalforge PXRD reflections of CsCl (a = 4.0) in 10..70 degrees, scaled by
# 1/1000 so peak intensities are few hundred counts.
LEBAIL_PEAKS = [
    (22.224_293_849_287_534, 364.624_503_388_214_8),
    (31.633_481_791_481_163, 980.456_329_387_792_2),
    (39.001_372_817_559_016, 119.677_877_950_192_31),
    (45.344_601_182_131_41, 172.362_957_785_907_17),
    (51.056_666_634_149_36, 168.277_429_241_674_34),
    (56.340_117_954_445_37, 353.210_827_456_793_75),
    (66.066_106_003_973_33, 108.606_554_027_889_72),
]

# xtalforge PXRD reflections of CsCl with the true a = 4.006 cell.
PAWLEY_PEAKS = [
    (22.190_584_587_894_172, 365.909_343_820_187_93),
    (31.584_864_179_741_395, 984.611_394_097_097),
    (38.940_598_874_883_307, 120.184_151_561_385_62),
    (45.272_913_677_964_56, 173.193_393_622_967_53),
    (50.974_713_156_848_999, 169.064_891_075_979_69),
    (56.248_225_976_232_426, 355.000_313_092_206_7),
    (65.954_542_723_452_235, 109.154_318_065_592_55),
]


def model(x: float, peaks: list[tuple[float, float]], zero: float, background: float, slope: float) -> float:
    y = background + slope * (x - START)
    normalization = 2.0 / FWHM * math.sqrt(LN_2 / math.pi)
    for position, intensity in peaks:
        delta = (x - (position + zero)) / FWHM
        y += intensity * normalization * math.exp(-4.0 * LN_2 * delta * delta)
    return y


def pattern(peaks, *, zero, background, slope, noise, seed) -> str:
    rng = random.Random(seed)
    count = int(round((STOP - START) / STEP)) + 1
    lines = []
    for index in range(count):
        x = START + index * STEP
        expected = model(x, peaks, zero, background, slope)
        if noise == "relative":
            value = expected + rng.gauss(0.0, 0.005 * expected)
        else:
            value = expected + rng.gauss(0.0, math.sqrt(max(expected, 1.0)))
        value = max(value, 1.0)
        sigma = math.sqrt(value)
        lines.append(f"{x:.4f} {value:.8f} {sigma:.8f}")
    return "\n".join(lines) + "\n"


def outputs() -> dict[Path, str]:
    return {
        OUT / "cscl_lebail.xye": pattern(
            LEBAIL_PEAKS,
            zero=0.0,
            background=2.0,
            slope=0.0,
            noise="relative",
            seed=20_261_214,
        ),
        OUT / "cscl_pawley.xye": pattern(
            PAWLEY_PEAKS,
            zero=0.03,
            background=50.0,
            slope=0.2,
            noise="poisson",
            seed=20_261_215,
        ),
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    arguments = parser.parse_args()
    failed = False
    for path, text in outputs().items():
        if arguments.check:
            if not path.is_file() or path.read_text() != text:
                print(f"reference drift: {path.relative_to(ROOT)}", file=sys.stderr)
                failed = True
        else:
            path.write_text(text)
            print(f"wrote {path.relative_to(ROOT)}")
    return 1 if failed else 0


if __name__ == "__main__":
    raise SystemExit(main())
