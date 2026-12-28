"""Drive a fitted two-port with CMOS and sample the receiving inverter."""

import cmath
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from mirch import study
from mirch.channel import fit_touchstone
from mirch.eye import Eye

BITS = "01011010"
UI = 500e-12


def fixture(path):
    # Synthetic matched reciprocal cable, DC to 20 GHz every 10 MHz.
    with path.open("w") as out:
        print("# Hz S RI R 50", file=out)
        for i in range(2001):
            f = i * 10_000_000
            s = 1j * math.tau * f
            h = cmath.exp(-s * 1e-9) / (1 + s * 100e-12)
            print(f, 0, 0, h.real, h.imag, h.real, h.imag, 0, 0, file=out)


def link(channel):
    points = ["0 0"]
    for i, (a, b) in enumerate(zip(BITS, BITS[1:]), 1):
        if a != b:
            points.extend([f"{500*i}p {1.8*int(a)}", f"{500*i+80}p {1.8*int(b)}"])
    return channel.subckt("channel") + f"""Vdd rail 0 1.8
Vpattern data 0 pwl({" ".join(points)})
.model nf nmos (level=1 vto=.45 kp=200u lambda=.04 cgs=30f cgd=5f)
.model pf pmos (level=1 vto=-.45 kp=100u lambda=.04 cgs=50f cgd=8f)
MtxN launch data 0 0 nf w=50u l=180n
MtxP launch data rail rail pf w=100u l=180n
Rs launch tx 35
Xc tx 0 rx 0 channel
Rload rx 0 100
MrxN out rx 0 0 nf w=5u l=180n
MrxP out rx rail rail pf w=10u l=180n
Cload out 0 60f
.tran to=5n maxstep=5p rtol=1e-4
.end
"""


def run(mirch):
    with TemporaryDirectory() as folder:
        path = Path(folder) / "sample.s2p"
        fixture(path)
        fit = fit_touchstone(path, mirch=mirch, ohms=(50, 50),
                             delays_s=(500e-12, 500e-12), max_error=1e-10)
        deck = Path(folder) / "link.cir"
        deck.write_text(link(fit))
        eye = Eye("v(out)", BITS, ui=UI, first=(1.08e-9, 1.35e-9))
        with study(deck, mirch=mirch, record=True) as design:
            for load in (100, 50):
                answer = design.edit("Rload.r", load).ask(**eye.probes)
                for phase in eye.read(answer):
                    yield dict(load_ohms=load, first_s=phase.first, opening_v=phase.height,
                               samples_v=phase.samples, validation_error=fit.validation_error)


if __name__ == "__main__":
    for result in run(sys.argv[1]):
        print(json.dumps(result))
