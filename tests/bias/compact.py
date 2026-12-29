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


CMG = "vth vdssat ids gm gds gmbs"
PSP = "vth vdss ids gm gds gmb"
BSIM = "vth vdsat vds"


def ngspice(path, engine, text, pins, drive, fields):
    instance = "m1" if fields == BSIM else "n1"
    opvars = " ".join(f"@{instance}[{name}]" for name in fields.split())
    sources = "".join(f"V{p} {p} 0 {x} ac {int(p==drive)}\n" for p, x in pins.items())
    probes = "print i(vd) i(vg) i(vs) i(vb)"
    deck = f"""independent terminal voltage drives
{text}
{sources}
.option reltol=1e-10 abstol=1e-15 vntol=1e-10
.control
{"pre_osdi ./model.osdi" if fields != BSIM else ""}
set numdgt=17
op
print {opvars}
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
    intrinsic = dict(re.findall(r"^@[mn]1\[(\w+)\] = (\S+)$", p.stdout, re.M))
    assert set(intrinsic) == set(fields.split()), (p.stdout, p.stderr)
    return dc, ac, intrinsic


def exercise(path, model, engine, card, pins, fields=BSIM, reference=None):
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
    assert "region" not in device
    close(device["saturation_margin"], abs(device["intrinsic_vds"]) - device["vdsat"])
    if fields == CMG:
        assert device["nfin"] == 3 and "w" not in device
        if device["level"] == 111:
            assert len(device["internal"]) == 3
    elif fields == BSIM:
        assert len(device["internal"]) == 7
        assert device["nf"] == 2 and device["m"] == 2.5
    for drive in pins:
        dc, ac, intrinsic = ngspice(path, engine, reference or card, pins, drive, fields)
        close(measured["value"], dc["d"], 1e-7, 5e-13)
        for pin in pins:
            close(device["terminals"][pin]["i"], dc[pin], 1e-7, 5e-13)
        if fields == BSIM:
            for key in ("vth", "vdsat", "vds"):
                name = "intrinsic_vds" if key=="vds" else key
                close(device[name], float(intrinsic[key]), 1e-7)
        else:
            for key, value in intrinsic.items():
                close(device["opvars"][key], float(value), 1e-7, 1e-13)
            polarity = -1 if device["type"] == "pmos" else 1
            wire = device["level"] == 107 and "geomod=3" in card
            sign = 1 if fields == PSP or wire else polarity
            close(device["vth"], sign * float(intrinsic["vth"]))
            close(device["vdsat"], float(intrinsic["vdss" if fields == PSP else "vdssat"]))
            contacts = {name.lower(): data["v"] for name, data in device["internal"].items()}
            drop = contacts.get("@m1[di]", pins["d"]) - contacts.get("@m1[si]", pins["s"])
            close(device["intrinsic_vds"], polarity * drop)
            assert abs(math.fsum(device["q"+p] for p in pins)) < 1e-26
            assert polarity * device["qg"] > 0
            if device["level"] == 111:
                assert device["terminals"]["g"]["q"] == 0
                close(device["qg"], device["internal"]["@M1[ge]"]["q"])
                assert device["qb"] == 0
        if drive != "s":
            field = {"g":"gm", "d":"gds", "b":"gmb"}[drive]
            close(device[field], ac["d"].real, 1e-7, 1e-12)
        if drive in "ds":
            close(device["cg"+drive], -ac["g"].imag / (2*math.pi*1000), 1e-7, 1e-24)


def headroom(model):
    # Repeated geometry and distinct biases must survive exact stamp reuse.
    command = ("--osdi", model, "bias", Path(__file__).with_name("headroom.cir"))
    report = json.loads(run(*command, "--json"))
    balanced(report, 1e-12)
    a, reverse, weak = [report["devices"][name] for name in ("M1", "M2", "M3")]
    assert a["intrinsic_vds"] < a["vdsat"] < a["vds"]
    assert a["saturation_margin"] < 0 < weak["saturation_margin"]
    assert a["opvars"]["ids"] > 1e5 * weak["opvars"]["ids"] > 0
    close(a["opvars"]["ids"], reverse["opvars"]["ids"])
    close(a["terminals"]["d"]["i"], -reverse["terminals"]["d"]["i"])
    close(a["gm"], -reverse["gm"])
    close(a["qd"], reverse["qs"])
    close(a["qs"], reverse["qd"])
    text = run(*command, "M1")
    assert "saturation_margin=" in text and "opvars" in text

    def at(vd):
        return json.loads(run(*command, "M1", f"Vd.dc={vd}", "--json"))["devices"]["M1"]

    assert at(.16)["saturation_margin"] > 0
    # No gate leakage here, so the gate contact carries the settled charge
    # derivative. Recover Cgd independently with two fresh DC solves.
    h = 1e-5
    close((at(.135-h)["qg"] - at(.135+h)["qg"])/(2*h), a["cgd"], 1e-6)


def process(path, engine, folder, fields):
    """Also exercise public cards prepared by pdk init --build-module."""
    model = folder/"process.osdi"
    (path/"model.osdi").unlink()
    (path/"model.osdi").symlink_to(model)
    cards = (folder/("process.inc" if fields == PSP else "process.lib")).read_text().splitlines()
    for kind in ("n", "p"):
        name = f"sg13_lv_{kind}mos" if fields == PSP else f"{kind}mos_rvt"
        card = next(row for row in cards if row.startswith(f".model {name} "))
        if fields == PSP:
            # Move the prepared fixed geometry back to ngspice's instance.
            instance = " ".join(word[6:] for word in card.split() if word.startswith("fixed_"))
            reference = " ".join(word for word in card.split() if not word.startswith("fixed_"))
            dims = " ".join(word for word in instance.split() if word.startswith(("w=", "l=")))
        else:
            dims = instance = "l=21n nfin=3"
            reference = card.replace(f"{kind}mos (level=107", f"bsimcmg_107 (devtype={int(kind=='n')}")
        mirch = f"M1 d g s b {name} {dims}\n{card}\n"
        ng = f"N1 d g s b {name} {instance}\n{reference}\n"
        pins = dict(d=.8, g=.76, s=0, b=0) if kind == "n" else dict(d=0, g=.04, s=.8, b=.8)
        exercise(path, model, engine, mirch, pins, fields, ng)
        pins["d"], pins["s"] = pins["s"], pins["d"]
        exercise(path, model, engine, mirch, pins, fields, ng)
    if fields == CMG:
        # Synthetic 107 cylindrical PMOS reports a normalized threshold.
        wire = """M1 d g s b wire l=30n nfin=3
.model wire pmos (level=107 geomod=3)
"""
        ref = wire.replace("M1 ", "N1 ").replace("pmos (level=107", "bsimcmg_107 (devtype=0")
        exercise(path, model, engine, wire, dict(d=0, g=.04, s=.8, b=.8), CMG, ref)


def main():
    model, engine = [Path(arg).resolve() for arg in sys.argv[2:4]]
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
            exercise(path, model, engine, card, pins)
        for kind, pins in [("n", dict(d=.8, g=.76, s=0, b=0)), ("p", dict(d=.8, g=.04, s=0, b=.8))]:
            card = f"""M1 d g s b test l=30n nfin=3
.model test {kind}mos (level=111 rdsmod=1 rgatemod=1 rgext=5)
"""
            reference = card.replace("M1 ", "N1 ").replace(f"{kind}mos (level=111",
                        f"bsimcmg_111 (type={1 if kind == 'n' else -1}")
            exercise(path, model, engine, card, pins, CMG, reference)
        headroom(model)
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
        if len(sys.argv) > 4:
            asap7, psp = [Path(arg).resolve() for arg in sys.argv[4:]]
            process(path, engine, asap7, CMG)
            process(path, engine, psp, PSP)


if __name__ == "__main__":
    main()
