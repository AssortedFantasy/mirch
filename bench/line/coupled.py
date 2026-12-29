"""A four-port dispersive line and the polarity of far-end crosstalk."""
import argparse
import json
from math import isfinite, sqrt, tau
from pathlib import Path
import subprocess
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from mirch.coupled import coupled_rlgc


PAIR = dict(length_m=.075, l_per_m=250e-9, c_per_m=100e-12, mutual_l_per_m=50e-9,
            ohms=50, max_hz=1e9, max_error=.003)
LOSS = dict(r_per_m=46, g_per_m=.003, mutual_g_per_m=.002, mutual_c_per_m=14e-12,
            conductor_poles=((240e6, 19), (2e9, 12)), dielectric_poles=((680e6, 16e-12),))


def solve(mirch, deck, *options):
    p = subprocess.run([mirch, *options], input=deck, text=True, timeout=60, capture_output=True)
    if p.returncode:
        raise ValueError(p.stderr or p.stdout)
    return json.loads(p.stdout)


def distributed(hz):
    # Work directly in the two conductors. Integrate the telegrapher
    # equations for y = (Va,Vb,50 Ia,50 Ib) in the forward direction.
    s = 1j*tau*hz
    z = 46 + s*250e-9 + 19*s/(s+tau*240e6) + 12*s/(s+tau*2e9)
    y = .003 + s*100e-12 + s*16e-12/(1+s/(tau*680e6))
    m, k = s*50e-9, .002+s*14e-12

    def propagate(a, b, u, v):
        # For this fixture ||length*generator||_infinity < 5, so
        # truncating exp at n=48 leaves a tail below 4e-29.
        state = [a, b, u, v]
        for n in range(1, 49):
            h = -.075/n
            a, b, u, v = (h*(z*u + m*v)/50, h*(z*v + m*u)/50,
                          h*50*(y*a + k*(a-b)), h*50*(y*b + k*(b-a)))
            state = [x+d for x, d in zip(state, (a, b, u, v))]
        return state

    # With the incident waves held fixed, solve the two equations
    # Vfar - 50 Ifar = 2 af for Vnear. Here I points towards the load.
    a, b, u, v = propagate(1, 0, -1, 0)
    p, q = a-u, b-v
    for i in range(4):
        near_a, near_b, far_a, far_b = (int(i == j) for j in range(4))
        a, b, u, v = propagate(0, 0, 2*near_a, 2*near_b)
        fa, fb = 2*far_a-a+u, 2*far_b-b+v
        va, vb = (p*fa-q*fb)/(p*p-q*q), (p*fb-q*fa)/(p*p-q*q)
        a, b, _, _ = propagate(va, vb, 2*near_a-va, 2*near_b-vb)
        yield va-near_a, vb-near_b, a-far_a, b-far_b


def dispersive(mirch):
    model = coupled_rlgc(**PAIR, **LOSS)
    deck = model.subckt("pair") + "X1 a b c d 0 pair\n.ac freq=10Meg\n"
    ports = [x for node in "abcd" for x in ("--port", f"{node},0,50")]
    rows = solve(mirch, deck, "ports", "-", *ports, "--linear", "3.1Meg", "999.3Meg", "93")
    errors = []
    for point in rows["points"]:
        for tx, column in enumerate(distributed(point["hz"])):
            for rx, target in enumerate(column):
                errors.append(abs(complex(*point["s"][rx][tx])-target))
    if len(errors) != 93*16 or not all(e <= PAIR["max_error"] for e in errors):
        raise ValueError(f"dispersive four-port mismatch, worst |ΔS| {max(errors)}")
    return dict(sections=model.sections, grid_error=model.max_error, off_grid_error=max(errors))


def drive(t, g):
    # The return at TXB is an ideal short. No charge in the NMOS.
    # Solve the load line by bisection across cutoff, saturation and triode.
    over = max(0., 1.2*min(1., (t-.2e-9)/1.5e-9)-.3)
    lo, hi = 0., 1.2
    for _ in range(56):
        v = (lo+hi)/2
        u = min(v, over)
        if (1.2-v)/56 > v*g + .15*u*(over-.5*u):
            lo = v
        else:
            hi = v
    return v


def victim(mirch, cm_pf, method, sections):
    cm = cm_pf*1e-12
    line = coupled_rlgc(**PAIR, r_per_m=0, g_per_m=0, mutual_c_per_m=cm,
                        method=method, min_sections=sections)
    ze, zo = sqrt(300e-9/100e-12), sqrt(200e-9/(100e-12+2*cm))
    te, to = .075*sqrt(300e-9*100e-12), .075*sqrt(200e-9*(100e-12+2*cm))
    g = (1/ze + 1/zo)/2
    deck = line.subckt("pair") + f"""Vdd power 0 1.2
Rup power a 56
Vgate gate 0 pwl(0 0 .2n 0 1.7n 1.2)
.model sw nmos (level=1 vto=.3 kp=.15 lambda=0)
M1 a gate 0 0 sw w=1u l=1u
X1 a 0 ra rb 0 pair
Ra ra 0 {ze}
Rb rb 0 {ze}
Rx ra rb {2/(1/zo-1/ze)}
.tran to=3n maxstep=2p rtol=1e-6 atol=1e-9
.measure area v(rb) integral from=0 to=3n
"""
    reference = {}
    for ps in range(0, 3000, 20):
        even, odd = drive(ps*1e-12-te, g), drive(ps*1e-12-to, g)
        for pin, sign in (("ra", 1), ("rb", -1)):
            deck += f".measure {pin}{ps} v({pin}) at={ps}p\n"
            reference[pin+str(ps)] = (even+sign*odd)/2
    answer = solve(mirch, deck, "-")
    values = {}
    for name, row in answer["results"].items():
        unit = "V*s" if name == "area" else "V"
        if row["status"] != "ok" or row["unit"] != unit or not isfinite(row["value"]):
            raise ValueError(f"{name} has invalid result {row}")
        values[name] = row["value"]
    expected = .5*(drive(0, g)-drive(3e-9, g))*(te-to)
    delta = max(abs(values[k]-target) for k, target in reference.items())
    error = abs(values["area"]-expected)
    if delta > .6e-3 or error > 1e-15 or (cm_pf == 25 and abs(values["area"]) > 1e-20):
        raise ValueError(f"{cm_pf} pF/m, {method}, ΔV {delta}, Δarea {error} V s")
    return dict(mutual_pf_m=cm_pf, method=method, sections=line.sections,
                steps=answer["stats"]["steps"], max_delta_V=delta,
                area_V_ps=values["area"]*1e12, expected_V_ps=expected*1e12)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--split", action="store_true", help="also exercise delayed histories")
    args = parser.parse_args()
    print(json.dumps(dispersive(args.mirch)))
    for cm in (5, 25, 45):
        print(json.dumps(victim(args.mirch, cm, "pi", 64)))
        if args.split:
            print(json.dumps(victim(args.mirch, cm, "split", 1)))


if __name__ == "__main__":
    main()
