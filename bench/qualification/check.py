"""Offline electrical release checks. Run with python3 check.py /path/to/mirch."""

import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

KT = 1.380649e-23 * 300.15  # J at the default 27 degrees C


def near(name, value, target, unit, rel=1e-9):
    if type(value) not in (int, float) or not math.isclose(value, target, rel_tol=rel):
        raise ValueError(f"{name} expected {target:.17g} {unit} within {rel:g} relative, got {value}")


def measured(results, key, unit):
    item = results[key]
    if item["status"] != "ok" or item["unit"] != unit:
        raise ValueError(f"{key} expected a valid {unit} measurement, got {item}")
    return item["value"]


def qualify(run):
    # Z4-01. Return current splits equally despite the ill-conditioned wire.
    result = run("weak return", """I1 a 0 1u
Rwire a b 1u
Rret b 0 1G
B1 b 0 I=1n*V(b)
.op
.measure weak v(b)
""")
    near("return voltage", measured(result, "weak", "V"), -1e-6 / 2e-9, "V")

    # Check KCL and Shockley's equation separately at the reported bias.
    result = run("junction", """V1 in 0 1
R1 in out 1k
D1 out 0 d
.model d d(is=1p n=1.2)
.op
.measure vd v(out)
.measure id i(V1)
""")
    v = measured(result, "vd", "V")
    i = -measured(result, "id", "A")
    near("resistor", i, (1-v)/1000, "A")
    near("diode", i, 1e-12 * math.expm1(v * 1.602176634e-19 / (1.2 * KT)), "A")

    # Z4-03. Replication scales the charge delivered but leaves RC unchanged.
    result = run("parallel RC", """V1 in 0 1
.parallel 17 in
R1 in out 1k
C1 out 0 1p ic=0
.endparallel
.tran to=40n init=given
.measure ready v(out) settled lower=.9999999 upper=1.0000001 to=20n
.measure q i(V1) integral from=.125n to=1.25n
""")
    near("settling", measured(result, "ready", "s"), -1e-9 * math.log1p(-.9999999), "s")
    q = -17e-12 * (math.exp(-.125) - math.exp(-1.25))
    near("partial charge", measured(result, "q", "C"), q, "C")

    # Z4-02. The two parsed binary64 rails differ by exactly 2^-10 V.
    result = run("cancellation", """V1 a 0 1e12
R1 a n1 1k
C1 n1 0 1p ic=1e12
V2 b 0 1000000000000.001
R2 b n2 1k
C2 n2 0 1p ic=1000000000000.001
.tran to=5n init=given
.measure area v(n1,n2) integral
""")
    near("differential area", measured(result, "area", "V*s"), -5e-9 * 2**-10, "V*s")

    # Z3-17. A matched line delays the half-amplitude copy by one flight.
    result = run("line", """V1 in 0 pulse(0 1 0 100p 100p 900p 2n)
R1 in a 50
T1 a 0 b 0 z0=50 td=1n
R2 b 0 50
.tran to=32n
.measure late v(b) at=31.5n
.measure edge v(b) rise=16 level=.25
""")
    near("received voltage", measured(result, "late", "V"), .5, "V")
    near("16th arrival", measured(result, "edge", "s"), 15*2e-9 + 1e-9 + 50e-12, "s")

    # Gate feedthrough and transconductance have different signs at the drain.
    result = run("MOS AC", """Vg g 0 1 ac 1
Vd d 0 2
.parallel 13 g d
Mn d g 0 0 n w=1u l=1u
.endparallel
.model n nmos (level=1 vto=.5 kp=1m cgs=2p cgd=3p)
.ac freq=1Meg
.measure re i(Vd) real
.measure im i(Vd) imag
""")
    near("drain real", measured(result, "re", "A"), -13 * 1e-3 * .5, "A")
    near("drain imag", measured(result, "im", "A"), 13 * math.tau * 1e6 * 3e-12, "A")

    # Z2-02. Q ~ 10,000 before coupling. Three points miss the resonance.
    # Equipartition constrains both the capacitor and the inverse L matrix.
    result = run("coupled noise", """Vin in 0 ac 1
Rp in p 3.16m
Lp p 0 1u
Ls s 0 1u
K1 Lp Ls .8
Rs s out 3.16m
C1 out 0 1n
.ac freq=1Meg
.measure cap v(out) mag
.measure winding i(Ls) mag
""", "--noise", "--input", "Vin", "--band", "100", "10G", "3", incomplete=True)
    for key, unit, variance in (("cap", "V", KT/1e-9), ("winding", "A", KT/(1e-6*(1-.8**2)))):
        trace = result[key]
        if (trace["unit"] != unit or trace["input_status"] != "possible_gain_null"
                or trace["input_rms"] is not None):
            raise ValueError(f"{key} expected output in {unit} and no input referral, got {trace}")
        near(key, trace["output_rms"], math.sqrt(variance), unit, rel=3e-7)

    # Z4-04. With no gate leakage, source charge is minus the change in Qg.
    device = """.model n nmos level=54 version=4.8.3 vth0=.4 u0=.04 capmod=0
Mn d g 0 0 n w=1u l=45n
Vdd d 0 1
"""
    charges = []
    for v in (0, 1):
        row = run(f"BSIM4 bias {v}", device + f"Vg g 0 {v}\n.op\n", "bias", "--json")
        charges.append(row["devices"]["Mn"]["terminals"]["g"]["q"])
    ramp = device + """Vg g 0 pwl(0 0 100p 1)
.tran to=100p maxstep=1p
.measure total i(Vg) integral
"""
    result = run("BSIM4 ramp", ramp)
    dq = charges[0] - charges[1]
    if not -5e-15 < dq < -1e-15:
        raise ValueError(f"unexpected BSIM4 gate charge {dq} C")
    near("gate charge", measured(result, "total", "C"), dq, "C", rel=1e-6)
    adjoint = run("BSIM4 adjoint", ramp, "sensitivity", "--compact-geometry", "--json")
    near("adjoint charge", measured(adjoint, "total", "C"), dq, "C", rel=1e-8)
    # This ideal card has no width offsets. Qg is proportional to W.
    near("width slope", adjoint["total"]["derivatives"]["Mn.w"] * 1e-6, dq, "C", rel=1e-6)


def main(binary):
    with tempfile.TemporaryDirectory(prefix="mirch qualification ") as cwd:
        def run(name, deck, *args, incomplete=False):
            proc = subprocess.run([binary, *args, "-"], cwd=cwd, input=deck, text=True,
                                  capture_output=True, timeout=10)
            row = json.loads(proc.stdout)
            status = "incomplete" if incomplete else "ok"
            if (proc.returncode != int(incomplete) or row["status"] != status
                    or row["solve"] != "ok"):
                raise ValueError(f"{name} exit {proc.returncode} {proc.stdout[:500]} {proc.stderr[:500]}")
            return row if "bias" in args else row["results"]

        qualify(run)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit("usage: python3 check.py /path/to/mirch")
    try:
        main(Path(sys.argv[1]).resolve())
    except (OSError, subprocess.TimeoutExpired, KeyError, ValueError, TypeError, OverflowError) as e:
        sys.exit(f"Electrical qualification failed ({e}). Replay with {sys.executable} {sys.argv[0]} {sys.argv[1]}")
