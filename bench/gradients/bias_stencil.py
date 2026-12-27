"""Compare bias differences across and beside a BSIM4 terminal reversal."""

import argparse
from functools import cache
import json
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


DEVICE = """Vd d 0 {bias} ac 1
Vg g 0 1
M1 d g 0 0 n w=1.1u l=180n
.model n nmos (level=54 version=4.8.3 vth0=.32 u0=.05)
.temp 27
"""
BIAS = 1e-6


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", help="BSIM4-enabled executable")
    parser.add_argument("--ngspice", help="also check with ngspice 47")
    args = parser.parse_args()
    with TemporaryDirectory() as tmp:
        deck = Path(tmp) / "bias.cir"
        deck.write_text(DEVICE.format(bias=BIAS) + """.ac freq=1G
.measure re i(Vd) real
.measure im i(Vd) imag
""")

        @cache
        def current(v):
            raw = subprocess.check_output(
                [args.mirch, "--generic", deck, f"Vd.dc={v:.17g}"], timeout=15)
            values = json.loads(raw)["results"]
            return complex(values["re"]["value"], values["im"]["value"])

        def reference(v):
            ng = Path(tmp) / "reference.cir"
            ng.write_text("BSIM4 bias check\n" + DEVICE.format(bias=v) + """.option reltol=1e-10 abstol=1e-15 vntol=1e-10
.control
set numdgt=17
ac lin 1 1e9 1e9
print i(vd)
.endc
.end
""")
            raw = subprocess.check_output([args.ngspice, "-n", "-b", ng], timeout=15, text=True)
            pair = re.search(r"^i\(vd\) = (\S+),(\S+)$", raw, re.M)
            if not pair:
                raise SystemExit(f"missing drain current at {v} V\n{raw}")
            return complex(*map(float, pair.groups()))

        def forward(sample, h):
            a, b, c = (sample(BIAS + i*h) for i in range(3))
            return (4*(b-a) - (c-a))/(2*h)

        def check(label, value, expected, rtol=1e-6):
            for a, b in ((value.real, expected.real), (value.imag, expected.imag)):
                if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-12):
                    raise SystemExit(f"{label} got {value}, expected near {expected}")

        # Approach zero independently from each side, removing the linear term.
        def limit(h):
            return 2*current(h) - current(2*h)

        jump = limit(1e-9) - limit(-1e-9)
        check("jump refinement", jump, limit(1e-8) - limit(-1e-8))
        local = forward(current, 5e-6)
        check("one-sided refinement", local, forward(current, 10e-6))
        if args.ngspice:
            check("ngspice one-sided slope", local, forward(reference, 2e-6))
        # Predict a wide secant from the two separate linear expansions.
        right = (current(2e-7) - current(1e-7))/1e-7
        left = (current(-1e-7) - current(-2e-7))/1e-7
        print(f"Right minus left drain current at zero {jump:.10g} A")
        print(f"Forward slope at +1 uV {local:.10g} A/V")
        print("Centered step (V)      real (A/V)      imag (A/V)")
        for h in (20e-6, 10e-6, 5e-6, 1e-7, 5e-8):
            slope = (current(BIAS+h) - current(BIAS-h))/(2*h)
            print(f"{h:17.3g} {slope.real:15.8g} {slope.imag:15.8g}")
            if h < BIAS:
                check(f"local h={h}", slope, local)
            else:
                predicted = (jump + right*(h+BIAS) + left*(h-BIAS))/(2*h)
                check(f"two-sided expansion h={h}", slope, predicted, rtol=1e-4)
            if h == 10e-6 and not (slope.imag*local.imag < 0 and
                                  abs(slope.real-local.real) > .3*abs(local.real)):
                raise SystemExit("the wide stencil no longer reproduces the bias error")


if __name__ == "__main__":
    main()
