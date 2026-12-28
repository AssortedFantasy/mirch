"""AC and transient external drain checks against an explicit series ammeter."""
import json
import math
from pathlib import Path
import subprocess
import sys

binary = Path(sys.argv[1]).resolve()


def solve(deck):
    p = subprocess.run([binary, "-"], input=deck, capture_output=True, text=True, timeout=30)
    row = json.loads(p.stdout)
    if p.returncode or row["status"] != "ok" or row["solve"] != "ok":
        raise ValueError(p.stderr or row)
    return row


for model, dims in (
        ("level=54 version=4.8.3 vth0=.4 u0=.05", "w=1u l=180n"),
        ("level=111 rdsmod=2", "nfin=2 l=30n"),
        ("level=111 rdsmod=1 rgatemod=1 rgext=10", "nfin=3 l=30n")):
    for sign in (1, -1):
        kind = "nmos" if sign > 0 else "pmos"
        card = model.replace("vth0=.4", f"vth0={sign*.4}")
        for method in ("ac", "sdirk2", "bdf", "trap"):
            ac = method=="ac"
            drive = f"{sign*.5} ac 1" if ac else f"pulse(0 {sign*.8} 100p 100p 100p 100p 800p)"
            circuit = f"""Vd vdd 0 {sign*.7}
Vs vdd out 0
Vg g 0 {drive}
M1 out g 0 0 n {dims}
.model n {kind} ({card})
"""
            if ac:
                circuit += ".ac freq=10G\n"
                probes = ("real", "imag")
            else:
                # Trap can exhaust time resolution on the BSIM4 control
                # alone at 1e-5. Compare both runs on its viable grid.
                rtol = "1e-4" if method=="trap" and "level=54" in card else "1e-5"
                circuit += f".tran method={method} to=440p maxstep=1p rtol={rtol} atol=1e-8\n"
                probes = ("at=80p", "at=115p", "at=170p", "at=265p", "at=350p",
                          "integral", "integral from=110p to=150p")
            control = "".join(f".measure a{i} i(Vs) {p}\n" for i,p in enumerate(probes))
            direct = "".join(f".measure m{i} i(M1) {p}\n" for i,p in enumerate(probes))
            alone = solve(circuit + control)
            both = solve(circuit + control + direct)
            for key in ("unknowns", "steps", "factors"):
                if alone["stats"][key] != both["stats"][key]:
                    raise ValueError(f"{method} {kind} {model} changed {key} with a drain probe")
            for i, p in enumerate(probes):
                unit, limit = ("C", 5e-19) if "integral" in p else ("A", 1e-14)
                m, a = (both["results"][f"{name}{i}"] for name in ("m", "a"))
                if not (m["unit"] == a["unit"] == unit and m["status"] == a["status"] == "ok"
                        and math.isclose(m["value"],a["value"],rel_tol=1e-8,abs_tol=limit)):
                    raise ValueError(f"{method} {kind} {model} {p} expected {a}, got {m}")
