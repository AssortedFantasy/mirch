"""Check AC thermometry and its R1 slope using only forward Mirch solves.

With Eg = Xti = 0 the saturation current is constant. Choose z = V/(kT/q)
first, solve T = T0 + Rth V I explicitly, then set the positive supply to
produce that bias through the two 1 ohm resistors. At balance V = I = 0
and the AC heat signal vanishes, yet d²(VI)/dV² = 2g. Dropping either
product-rule term halves the predicted sensitivity.
"""

import argparse
import json
from math import exp, expm1, pi
import subprocess

K = 1.380649e-23 / 1.602176634e-19
S = 2j*pi*1000
POINTS = (-1, 0, 1.5)


def reference(z):
    i = .01*expm1(z)
    t = 300.15/(1-100*K*z*i)
    v = K*t*z
    supply = 1 + 2*v + i
    g = .01*exp(z)/(K*t)
    h = -g*v/t  # dI/dT at fixed V

    # Linearized charge and heat balances, with the same DC Jacobian at s=0.
    def solve(s, electrical, thermal):
        a, b = 2+g+s*1e-6, h
        c, d = -i-v*g, .01-v*h+s*1e-6
        det = a*d-b*c
        return (d*electrical-b*thermal)/det, (a*thermal-c*electrical)/det

    ac, heat = solve(S, 1, 0)
    dv, dt = solve(0, v-supply, 0)  # DC slope at R1 = 1 ohm
    dz = (dv-K*z*dt)/(K*t)
    dg = g*(dz-dt/t)
    dh = -K*(g*dz+z*dg)
    # Differentiate A y = b, including the change in the AC drive and
    # in both terms of d(VI)/dV = I + Vg as the operating point moves.
    di = g*dv+h*dt
    _, slope = solve(S, -1+(1-dg)*ac-dh*heat,
                     (di+dv*g+v*dg)*ac+(dv*h+v*dh)*heat)
    if z == 0:
        exact = -2*g/((2+g)*(2+g+S*1e-6)*(.01+S*1e-6))
        assert heat == 0 and abs(slope-exact) < 1e-13
    return supply, heat, slope


def deck(supply, resistance):
    return f"""Vp p 0 {supply} ac 1
Vn n 0 -1
R1 p x {resistance}
R2 n x 1
D1 x 0 sensor
.model sensor d is=.01 eg=0 xti=0 rth=100 cth=1u cj0=1u
.ac freq=1k
.measure re v(@D1[dt]) real
.measure im v(@D1[dt]) imag
"""


def forward(exe, supply, resistance):
    text = deck(supply, resistance)
    p = subprocess.run([exe, "-"], input=text, text=True, capture_output=True, timeout=10)
    if p.returncode:
        raise RuntimeError((p.stderr, text))
    rows = json.loads(p.stdout)["results"]
    if any(r["unit"] != "K" or r["status"] != "ok" for r in rows.values()):
        raise RuntimeError((rows, text))
    return complex(rows["re"]["value"], rows["im"]["value"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", nargs="?", default="out/mirch")
    parser.add_argument("--deck", type=float, choices=POINTS, help="emit the nominal circuit at z")
    args = parser.parse_args()
    if args.deck is not None:
        print(deck(reference(args.deck)[0], 1), end="")
        return
    for z in POINTS:
        supply, heat, slope = reference(z)

        def centered(step):
            return (forward(args.exe, supply, 1+step)-forward(args.exe, supply, 1-step))/(2*step)

        measured = forward(args.exe, supply, 1)
        coarse, fine = centered(1e-4), centered(5e-5)
        estimate = fine+(fine-coarse)/3
        print(f"z={z:4g}  rise={heat:.9g} K  d(rise)/dR1={slope:.9g} K/ohm"
              f"  slope error={abs(estimate-slope):.3g} K/ohm")
        if not (abs(measured-heat) < 1e-9 and abs(coarse-fine) < 1e-4
                and abs(estimate-slope) < 1e-7):
            raise AssertionError((z, heat, measured, slope, coarse, fine, estimate))


if __name__ == "__main__":
    main()
