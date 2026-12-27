"""Compare operating-point readouts with independently driven ngspice DC and AC pins."""
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory

from check import balanced, close, run


def ngspice(path, engine, card, pins, drive, cmg):
    text = card
    if cmg:
        text = card.replace("M1 ", "N1 ").replace("nmos (level=111", "bsimcmg_111 (type=1")
    sources = "".join(f"V{p} {p} 0 {x} ac {int(p==drive)}\n" for p, x in pins.items())
    probes = "print i(vd) i(vg) i(vs) i(vb)"
    deck = f"""independent terminal voltage drives
{text}
{sources}
.option reltol=1e-10 abstol=1e-15 vntol=1e-10
.control
{"pre_osdi ./model.osdi" if cmg else ""}
set numdgt=17
op
{"" if cmg else "print @m1[vth] @m1[vdsat] @m1[vds]"}
{probes}
ac lin 1 1k 1k
{probes}
.endc
.end
"""
    (path/"ng.cir").write_text(deck)
    p = subprocess.run([engine, "-n", "-b", "ng.cir"], cwd=path, capture_output=True, text=True,
                       timeout=15, env=dict(os.environ, OMP_NUM_THREADS="1"))
    outputs = re.findall(r"^i\(v([dgsb])\) = (\S+)$", p.stdout, re.M)
    assert not p.returncode and "".join(k for k, _ in outputs) == "dgsb"*2, (deck, p.stderr, p.stdout)
    # Positive device current is the negative of the source current.
    dc = {k: -float(x) for k, x in outputs[:4]}
    ac = {k: -complex(*map(float, x.split(","))) for k, x in outputs[4:]}
    intrinsic = dict(re.findall(r"^@m1\[(\w+)\] = (\S+)$", p.stdout, re.M))
    return dc, ac, intrinsic


def exercise(path, model, engine, card, pins, cmg):
    deck = card + "".join(f"V{p} {p} 0 {x}\n" for p, x in pins.items()) + ".op\n"
    report = json.loads(run("--osdi", model, "bias", "-", "--json", deck=deck))
    balanced(report, 1e-12)
    device = report["devices"]["M1"]
    direct = json.loads(run("--osdi", model, "-", "--ask", "drain i(M1)",
                            "--ask", "supply i(Vd)", deck=deck))["results"]
    measured = direct["drain"]
    assert measured["status"] == "ok" and measured["unit"] == "A"
    close(measured["value"], -direct["supply"]["value"], 1e-7, 5e-13)
    close(measured["value"], device["terminals"]["d"]["i"])
    assert device == json.loads(run("bias", "-", "m1", "--osdi", model, "--json",
                                   deck=deck))["devices"]["M1"]
    assert len(device["internal"]) == (3 if cmg else 7)
    assert "region" not in device
    if cmg:
        assert device["nfin"] == 3 and "w" not in device and "vth" not in device
    else:
        assert device["nf"] == 2 and device["m"] == 2.5
    for drive in pins:
        dc, ac, intrinsic = ngspice(path, engine, card, pins, drive, cmg)
        close(measured["value"], dc["d"], 1e-7, 5e-13)
        for pin in pins:
            close(device["terminals"][pin]["i"], dc[pin], 1e-7, 5e-13)
        if not cmg:
            for key in ("vth", "vdsat", "vds"):
                name = "intrinsic_vds" if key=="vds" else key
                close(device[name], float(intrinsic[key]), 1e-7)
            close(device["saturation_margin"], abs(device["intrinsic_vds"]) - device["vdsat"])
        if drive != "s":
            field = {"g":"gm", "d":"gds", "b":"gmb"}[drive]
            close(device[field], ac["d"].real, 1e-7, 1e-12)
        if drive in "ds":
            close(device["cg"+drive], -ac["g"].imag / (2*math.pi*1000), 1e-7, 1e-24)


def main():
    model, engine = [Path(arg).resolve() for arg in sys.argv[2:]]
    with TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path/"model.osdi").symlink_to(model)
        for pmos in [False, True]:
            # Exercise inverse operation with a PMOS and a hot corner.
            card = f""".temp {125 if pmos else 25}
M1 d g s b test w=2u l=180n nf=2 m=2.5 ad=1e-13 as=2e-13 pd=2.4u ps=2.8u nrd=2 nrs=1
.model test {"p" if pmos else "n"}mos (level=54 version=4.8.3 rgatemod=3 rbodymod=1 rdsmod=1 rsh=17 rshg=8 tnom=30 vth0={"-" if pmos else ""}.44 u0=.06)
"""
            pins = dict(d=1.1, g=.2, s=.4, b=1.25) if pmos else dict(d=.8, g=1., s=.1, b=-.05)
            exercise(path, model, engine, card, pins, False)
        card = """M1 d g s b test l=30n nfin=3
.model test nmos (level=111 rdsmod=1 rgatemod=1 rgext=5)
"""
        exercise(path, model, engine, card, dict(d=.8, g=.76, s=0, b=0), True)
        # Tied body and source, shared model and geometry, unequal gate
        # biases. The private and external rows still have to conserve.
        deck = """Vd d 0 .7
Vg g 0 .9
M1 d d 0 0 card w=600n l=180n
M2 d g 0 0 card w=600n l=180n
.model card nmos (level=54 vth0=.42 rbodymod=1)
.op
"""
        report = json.loads(run("bias", "-", "--json", deck=deck))
        balanced(report)
        a, b = [report["devices"][name] for name in ("M1", "M2")]
        assert a["vdsat"] < b["vdsat"]
        assert a["terminals"]["g"]["i"] == 0 < a["terminals"]["d"]["i"]
        assert a["terminals"]["g"]["q"] != a["terminals"]["d"]["q"]


if __name__ == "__main__":
    main()
