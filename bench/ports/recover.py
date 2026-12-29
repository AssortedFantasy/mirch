"""Which receiver termination passes both deadlines after a Touchstone fit?"""
import argparse
import json
from math import isfinite, sqrt, tau
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "python"))
from mirch.channel import fit_touchstone


PHYSICAL = """R1 tx x 13
Rbx x 0 360
Cx x 0 .5p
R2 x y 45
Rby y 0 810
Cy y 0 2p
R3 y z 17
Cz z 0 .9p
R4 z rx 19
"""


def scattering(hz):
    # Cascaded series R and shunt Y in ABCD form. The two-port is
    # reciprocal but asymmetric, so the two reflections must differ.
    s = 1j*tau*hz
    a, b, c, d = 1., 13., 0., 1.
    for y, r in ((s*.5e-12+1/360, 45), (s*2e-12+1/810, 17), (s*.9e-12, 19)):
        a, c = a+b*y, c+d*y
        b, d = b+a*r, d+c*r
    den = a + b/50 + c*50 + d
    return (a+b/50-c*50-d)/den, 2/den, 2/den, (-a+b/50-c*50+d)/den


def solve(mirch, text, *options):
    proc = subprocess.run([mirch, *options], input=text, capture_output=True, text=True, timeout=20)
    if proc.returncode:
        raise ValueError(proc.stderr or proc.stdout)
    return json.loads(proc.stdout)


def synthesize(mirch, directory):
    path = directory / "board.s2p"
    with path.open("w") as stream:
        print("# Hz S RI R 50", file=stream)
        for hz in [0] + [2e6*10**(i/20) for i in range(81)]:
            print(hz, *(x for z in scattering(hz) for x in (z.real, z.imag)), file=stream)
    options = dict(mirch=mirch, ohms=(50, 50), delays_s=(0, 0), max_error=1e-8)
    try:
        fit_touchstone(path, order=2, **options)
    except ValueError as exc:
        if "error" not in str(exc):
            raise
    else:
        raise ValueError("two poles cannot recover this three-pole response at 1e-8")
    fit = fit_touchstone(path, order=3, **options)
    channel = fit.subckt("board") + "X1 tx 0 rx 0 board\n"
    # Ask the solver about the emitted subcircuit, including all
    # controlled-source signs, state scales and pin connections.
    points = solve(mirch, channel + ".ac freq=10Meg\n", "ports", "-", "--port", "tx,0,50",
                   "--port", "rx,0,50", "--linear", "7Meg", "19993Meg", "227")["points"]
    errors = [abs(complex(*value)-expected)
              for p in points for row, pair in zip(p["s"], (0, 2), strict=True)
              for value, expected in zip(row, scattering(p["hz"])[pair:pair+2], strict=True)]
    if len(errors) != 227*4 or not all(e < 1e-8 for e in errors):
        raise ValueError(f"emitted network disagrees with ABCD, worst |ΔS| {max(errors)}")
    print(json.dumps(dict(fit_error=fit.fit_error, validation_error=fit.validation_error,
                          off_grid_error=max(errors))))
    return channel


def deck(channel, load):
    lines = [channel, f"""Vdd d 0 1.2
Rup d tx 44
Vgate g 0 pwl(0 0 200p 0 250p 1.2 1n 1.2 1.05n 0)
.model sw nmos (level=1 vto=.3 kp=.12 lambda=0)
M1 tx g 0 0 sw w=1u l=1u
M2 rx rx 0 0 sw w=1u l=1u
Rload rx 0 {load}
.tran to=2n maxstep=1p rtol=1e-6 atol=1e-9
.measure fall v(rx) fall=1 level=.29
.measure rise v(rx) rise=1 level=.29
.measure charge i(Vdd) integral from=0 to=2n"""]
    lines.extend(f".measure {p}{ps} v({p}) at={ps}p" for ps in range(0, 2001, 25)
                 for p in ("tx", "rx"))
    return "\n".join(lines) + "\n"


def initial(load):
    # At t=0 the driver is off. Guess Vrx and work backwards through
    # each shunt until the required supply equals 1.2 V.
    lo, hi = 0., 1.2
    for _ in range(55):
        rx = (lo+hi)/2
        i = rx/load + .06*max(rx-.3, 0)**2
        z = rx + 19*i
        y = z + 17*i
        i += y/810
        x = y + 45*i
        if x + (13+44)*(i+x/360) < 1.2:
            lo = rx
        else:
            hi = rx
    return x, y, z, 0.


def terminals(t, state, load):
    # Close each MOS load line algebraically before evaluating the RC
    # derivatives. Time is in ps. TX may leave saturation, RX cannot.
    x, _, z, _ = state
    gate = 1.2 * max(0., min((t-200)/50, 1., (1050-t)/50))
    over = max(gate-.3, 0.)
    g, j = 1/44 + 1/13, 1.2/44 + x/13
    tx = (j-.06*over**2)/g
    if tx < over:
        b = g + .12*over
        tx = 2*j/(b + sqrt(b*b-.24*j))
    g, j = 1/19 + 1/load, z/19
    excess = j-.3*g
    rx = j/g if excess <= 0 else .3 + 2*excess/(g+sqrt(g*g+.24*excess))
    return tx, rx


def reference(load, per_ps):
    # Classical RK4 on the three physical capacitors and signed charge.
    def rhs(t, state):
        tx, rx = terminals(t, state, load)
        x, y, z, _ = state
        return (((tx-x)/13+(y-x)/45-x/360)/.5, ((x-y)/45+(z-y)/17-y/810)/2,
                ((y-z)/17+(rx-z)/19)/.9, (tx-1.2)/44)

    result = {}
    state = initial(load)
    dt = 1/per_ps
    previous = None
    for i in range(2000*per_ps+1):
        t = i*dt
        tx, rx = terminals(t, state, load)
        if i % (25*per_ps) == 0:
            result[f"tx{int(t)}"], result[f"rx{int(t)}"] = tx, rx
        if previous is not None and (previous < .29) != (rx < .29):
            key = "fall" if rx < previous else "rise"
            result.setdefault(key, (t-dt*(rx-.29)/(rx-previous))*1e-12)
        previous = rx
        if t == 2000:
            break
        a = rhs(t, state)
        b = rhs(t+dt/2, [x+dt*y/2 for x, y in zip(state, a)])
        c = rhs(t+dt/2, [x+dt*y/2 for x, y in zip(state, b)])
        d = rhs(t+dt, [x+dt*y for x, y in zip(state, c)])
        state = [x+dt*(k1+2*k2+2*k3+k4)/6 for x, k1, k2, k3, k4 in zip(state, a, b, c, d)]
    result["charge"] = state[3]*1e-12
    return result


def compare(actual, ref):
    if actual.keys() != ref.keys() or not all(isfinite(x) for x in actual.values()):
        raise ValueError("missing or nonfinite measurements")
    delta = {k: abs(v-ref[k]) for k, v in actual.items()}
    timing = max(delta.pop("fall"), delta.pop("rise"))
    charge = delta.pop("charge")
    peak = max(delta.values())
    if peak > 5e-6 or charge > 1e-16 or timing > 5e-15:
        raise ValueError(f"ΔV {peak}, Δt {timing}, ΔQ {charge}")
    return dict(delta_V=peak, delta_s=timing, delta_C=charge)


def run(mirch, path):
    channel = synthesize(mirch, path)
    for load in (65, 150, 500):
        ref = reference(load, 8)
        checks = dict(refinement=compare(reference(load, 4), ref))
        for name, model in (("physical", PHYSICAL), ("fit", channel)):
            text = deck(model, load)
            (path / f"{name}-{load}.cir").write_text(text)
            response = solve(mirch, text, "-")
            data = {}
            for key, row in response["results"].items():
                unit = {"charge": "C", "fall": "s", "rise": "s"}.get(key, "V")
                if row["status"] != "ok" or row["unit"] != unit:
                    raise ValueError(f"{key} has invalid result {row}")
                data[key] = row["value"]
            checks[name] = compare(data, ref)
            passed = data["fall"] <= 400e-12 and data["rise"] <= 1180e-12
            if passed != (load == 150):
                raise ValueError(f"wrong {name} decision at {load} Ω")
        print(json.dumps(dict(load_ohm=load, fall_ps=data["fall"]*1e12,
                              rise_ps=data["rise"]*1e12, passed=passed, **checks)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--save", type=Path, help="write the Touchstone file and decks to a new directory")
    args = parser.parse_args()
    if args.save:
        args.save.mkdir()
        run(args.mirch, args.save)
    else:
        with TemporaryDirectory() as tmp:
            run(args.mirch, Path(tmp))


if __name__ == "__main__":
    main()
