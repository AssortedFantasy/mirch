"""Check synchronized replicas against independent equations and explicit circuits."""

import json
import math
from pathlib import Path
import subprocess
import sys

BINARY = Path(sys.argv[1]).resolve()
EXAMPLE = Path(__file__).resolve().parents[2] / "examples/million.cir"


def simulate(deck, *args, reject=False):
    cmd = [BINARY, "-", *args]
    p = subprocess.run(cmd, capture_output=True, text=True, input=deck, timeout=5)
    record = json.loads(p.stdout)
    if reject:
        if p.returncode and record["status"] == "invalid" and record["error"]["code"] in (
                "E_PARALLEL", "E_RANGE", "E_MODEL"):
            return
    elif not p.returncode and record["status"] == "ok":
        return record["results"]
    raise AssertionError(f"Unexpected result for {args}\n{deck}\n{p.stdout} {p.stderr}")


def expect(values, name, target, rel=1e-12):
    actual = values[name]["value"]
    if not math.isclose(actual, target, rel_tol=rel):
        raise AssertionError(f"{name} expected {target:.17g}, got {actual:.17g}, tolerance {rel}")


def branches():
    example = EXAMPLE.read_text()
    for copies in (1, 7, 999_999):
        for resistance in (1e6, 3e6):
            for opts, tol in (((), 1e-12), (("--generic",), 3e-5)):
                values = simulate(example, f"copies={copies}", f"Rcell.r={resistance}", *opts)
                expect(values, "typical", math.log(2) * resistance * 1e-12, tol)
                expect(values, "edited", math.log(2) * 2e-6, tol)
                current = copies * math.exp(-1e6 / resistance) / resistance + math.exp(-.5) / 2e6
                expect(values, "rail_current", -current, tol)


def transistor():
    common = """Vg g 0 1 ac 1
Vd d 0 2
Mx d g 0 0 n w=1u l=1u
.model n nmos (level=1 vto=.5 kp=1m cgs=2p cgd=3p)
"""
    ac = """.ac freq=1Meg
.measure dr i(Vd) real
.measure di i(Vd) imag
.measure gi i(Vg) imag
"""
    device = "M{} d g 0 0 n w=1u l=1u\n"
    for n in (1, 3, 1_000_000):
        grouped = common + f".parallel {n} g d\n" + device.format("n") + ".endparallel\n"
        bias = simulate(grouped + ".op\n.measure id i(Vd)\n")
        expect(bias, "id", -125e-6 * (n + 1))
        result = simulate(grouped + ac)
        omega = math.tau * 1e6
        expect(result, "dr", -5e-4 * (n + 1))
        expect(result, "di", omega * 3e-12 * (n + 1))
        expect(result, "gi", -omega * 5e-12 * (n + 1))
        if n == 3:
            explicit = simulate(common + "".join(device.format(i) for i in range(n)) + ac)
            for name in result:
                expect(result, name, explicit[name]["value"])


def switching():
    deck = EXAMPLE.with_name("million_inverters.cir").read_text()
    single = simulate(deck.replace(".parallel {n} vdd in\n", "").replace(".endparallel\n", ""))
    if not (single["charge"]["value"] < 0):
        raise AssertionError(f"Expected delivered charge, got {single}")
    for copies in [3, 1_000_000]:
        values = simulate(deck, f"n={copies}")
        for edge in ["down", "up"]:
            expect(values, edge, single[edge]["value"], 1e-5)
        expect(values, "charge", single["charge"]["value"] * copies, 1e-5)


def diode():
    deck = """V1 0 rail -0.4
.parallel 17 rail
D1 rail 0 junction
.endparallel
.model junction d (is=1p n=2)
.op
.measure i i(V1)
"""
    vt = 300.15 * 1.380649e-23 / 1.602176634e-19
    expect(simulate(deck), "i", 17e-12 * math.expm1(.4 / (2 * vt)))


def adversaries():
    group = ".parallel 2 rail\nR1 rail local 1k\n.endparallel\n"
    for bad in (
        group + "G1 rail 0 LOCAL 0 1\n",
        group + "M1 rail rail 0 local n\n.model n nmos\n",
        group + ".parallel 3 rail\nR2 rail local 2k\n.endparallel\n",
        group.replace(" rail\n", "\n"),
        group.replace("rail", "other") + "R0 rail other 1k\n",
        group.replace(" 2 ", " 0 "),
        group.replace(" 2 ", " 1.5 "),
        group.replace("1k", "1e-308"),
        group.replace("R1 rail local 1k", "C1 rail local 1e308"),
        group.replace("R1 rail local 1k", "L1 rail local 1u"),
        group.replace("R1 rail local 1k", "M1 rail rail 0 0 n") + ".model n nmos (level=54)\n",
        ".parallel 2 rail\n.endparallel\n",
        ".parallel 2 rail\n.include unrelated\n.endparallel\n",
        ".parallel 2 rail\n" + group + ".endparallel\n",
        ".endparallel\n",
        group.removesuffix(".endparallel\n"),
    ):
        simulate("V1 rail 0 1\n.op\n" + bad, "--inspect", reject=True)


if __name__ == "__main__":
    branches()
    transistor()
    switching()
    diode()
    adversaries()
