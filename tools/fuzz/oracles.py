"""Independent predictions for the small public circuits."""

from dataclasses import dataclass
import math
from pathlib import Path


@dataclass(frozen=True)
class Target:
    value: float
    unit: str
    atol: float


@dataclass(frozen=True)
class Case:
    name: str
    deck: str
    targets: dict[str, Target]


def load_line(vin: float, series: float, shunt: float, saturation: float,
              emission: float, *, pair: bool = True) -> float:
    """Bisect the monotone KCL of a diode or antiparallel pair to ground.

    All resistances and emission factors are positive. An infinite shunt is
    an open circuit. The passive load keeps the root between ground and Vin.
    """
    if not saturation:
        return vin / (1 + series / shunt)
    vt = emission * 300.15 * 1.380649e-23 / 1.602176634e-19

    def current(v: float) -> float:
        # Far beyond the turn-on knee only the sign is needed to bisect.
        return math.inf if v / vt > 700 else saturation * math.expm1(v / vt)

    lo, hi = sorted((0.0, vin))
    for _ in range(90):
        v = (lo + hi) / 2
        residual = (v - vin) / series + v / shunt + current(v)
        if pair:
            residual -= current(-v)
        if residual > 0:
            hi = v
        else:
            lo = v
    return (lo + hi) / 2


def hb_targets(kp: float) -> dict[str, Target]:
    """Integrate the clipped square-law channel over its conducting arc."""
    bias, amp = 0.332 - 0.5366, 0.427
    angle = math.acos(-bias / amp)
    s = math.sin(angle)
    area = angle + s * math.cos(angle)
    # Vds = 1 V exceeds the peak overdrive. W/L = 1 and lambda = 0.
    dc = -kp / (2 * math.pi) * (bias**2 * angle + 2 * bias * amp * s + amp**2 * area / 2)
    h1 = kp / math.pi * (bias**2 * s + bias * amp * area + amp**2 * (s - s**3 / 3))
    return {"dc": Target(dc, "A", kp * 1e-10), "h1": Target(h1, "A", kp * 1e-10)}


def regressions():
    def read(number):
        (path,) = Path(__file__).with_name("repro").glob(f"bug{number}_*.cir")
        return path.read_text()

    island = read(1)
    split = read(2)
    shift = read(3)
    for name, control, variant, va in [
        ("island", "".join(s for s in island.splitlines(True) if "_iso" not in s), island,
         load_line(-2.653, 793.3, 16289, 9.957e-10, 1.773)),
        ("split", split.replace("R1_a in m 569.51\nR1_b m a 430.49", "R1 in a 1000"), split,
         load_line(1000, 1000, math.inf, 1e-14, 1, pair=False)),
        ("shift", shift.replace("Vcm g 0 100", "Vcm g 0 0"), shift,
         load_line(-3.585, 10720, 37990, 3.35e-13, 1.416)),
    ]:
        targets = {"va": Target(va, "V", 1e-8)}
        yield Case(name + "-control", control, targets)
        yield Case(name, variant, targets)

    # ngspice-47, 5 ps and 2 ps refinements. See README for reproduction.
    yield Case("bipolar", read(4), {
        "von": Target(2.161199, "V", 2e-5),
        "vfall": Target(2.025513, "V", 2e-5),
        "vend": Target(4.999996, "V", 2e-6),
        "qcc": Target(-6.465213e-10, "C", 2e-14),
    })
    hb = read(5)
    yield Case("hb-control", hb.replace("kp=89", "kp=0.89"), hb_targets(0.89))
    yield Case("hb", hb, hb_targets(89))
