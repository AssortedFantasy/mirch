"""Compare mixed-model adjoints with fresh adaptive runs and optional ngspice Gear."""

import argparse
import bisect
from itertools import pairwise
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
DECK = (HERE / "mixed.cir").read_text()
PASSIVES = {"Rb.r", "Rpull.r", "Rback.r", "Cfeed.c", "Cload.c", "Lwire.l"}
GEOMETRY = {"M1.w", "M1.l", "M2.l"}
STEP = .001


def run(args, text, *options, fail=False, edit=()):
    cmd = [args.mirch, *options, "--osdi", args.model, "-", *edit]
    p = subprocess.run(cmd, input=text, capture_output=True, text=True, timeout=30)
    if (p.returncode != 0) != fail:
        raise ValueError(f"{cmd} {p.stderr[:500]} {text[:200]}")
    return json.loads(p.stdout)


def ngspice(args, path, name, value, step):
    # Bind a fresh device card and integrate on an independent Gear grid.
    key, field = name.split(".")
    lines = DECK.partition(".tran")[0].splitlines()
    for i, line in enumerate(lines):
        words = line.split()
        if words[0] != key:
            continue
        if key.startswith("M"):
            j, = [j for j, w in enumerate(words) if w.startswith(field+"=")]
            words[j] = f"{field}={value:.17g}"
        else:
            words[-1] = f"{value:.17g}"
        lines[i] = " ".join(words)
    circuit = "\n".join(lines).replace("M2 ", "N2 ").replace("nmos (level=111", "bsimcmg_111 (type=1")
    (path/"ng.cir").write_text(f"""mixed feedback
{circuit}
.options method=gear maxord=2 reltol=1e-6 vntol=1e-8 abstol=1e-12 chgtol=1e-21 klu
.tran {step} 600p 0 {step}
.control
pre_osdi ./model.osdi
set numdgt=17
set wr_singlescale
run
wrdata wave.dat v(out) v(col) i(vs)
.endc
.end
""")
    data = path/"wave.dat"
    data.unlink(missing_ok=True)
    proc = subprocess.run([args.ngspice, "-n", "-b", "ng.cir"], cwd=path,
                          capture_output=True, text=True, timeout=30,
                          env=dict(os.environ, OMP_NUM_THREADS="1"))
    if proc.returncode or not data.exists() or "warning" in proc.stderr.lower():
        raise ValueError(proc.stderr[:500] + proc.stdout[:500])
    wave = [tuple(map(float,row.split())) for row in data.read_text().splitlines()]
    if wave[0][0] != 0 or not math.isclose(wave[-1][0],600e-12):
        raise ValueError("incomplete external transient")
    def sample(t):
        i = bisect.bisect_left(wave,(t,))
        a,b = wave[i-1:i+1]
        return tuple(x+(y-x)*(t-a[0])/(b[0]-a[0]) for x,y in zip(a,b))
    edge, = [a[0]+(b[0]-a[0])*(.9-a[2])/(b[2]-a[2]) for a,b in pairwise(wave)
             if a[2] > .9 >= b[2]]
    clipped = [sample(80e-12)] + [p for p in wave if 80e-12<p[0]<501e-12] + [sample(501e-12)]
    charge = math.fsum((a[3]+b[3])*(b[0]-a[0])*.5 for a,b in pairwise(clipped))
    _,out,col,_ = sample(280e-12)
    return dict(bias=wave[0][2], delta=out-col, current=-sample(340e-12)[3],
                charge=charge, end=wave[-1][1], edge=edge)


def verify(args, path):
    def gradient(text, geometry=False, fail=False):
        flags = ["--compact-geometry"] if geometry else []
        return run(args,text,"sensitivity","--json",*flags,fail=fail)

    plain = gradient(DECK)
    full = gradient(DECK,geometry=True)
    assert not plain["numerical_geometry"]
    assert set(full["numerical_geometry"]) == GEOMETRY
    assert set(plain["parameters"]) == PASSIVES
    assert set(full["parameters"]) == PASSIVES | GEOMETRY
    assert full["reverse_factors"] <= 2*full["steps"]+1 < full["reverse_solves"]
    for key,r in plain["results"].items():
        g = full["results"][key]
        assert g["value"] == r["value"]
        assert all(g["derivatives"][k] == v for k,v in r["derivatives"].items())

    # An automatic bin cut may swap the device card on opposite sides.
    # Keep ordinary RLC gradients, refuse a fixed-card geometry derivative.
    cut = DECK.replace(".model planar nmos (", ".model planar.1 nmos (wmin=470n wmax=2u lmin=1n lmax=1u ")
    cut += ".model planar.2 nmos (level=54 wmin=1n wmax=470n lmin=1n lmax=1u vth0=.6)\n"
    assert set(gradient(cut)["parameters"]) == PASSIVES
    bad = gradient(cut,geometry=True,fail=True)
    assert bad["error"]["code"] == "E_SENSITIVITY" and "results" not in bad

    # The same compact model and geometry at different biases may share
    # setup. Derivative coordinates and local currents stay independent.
    supply = "Vd d 0 .7\n.model n nmos (level=54 version=4.8.3 vth0=.42 rbodymod=1)\n"
    parts = [f"Vg{i} g{i} 0 {v}\nM{i} d g{i} 0 0 n w=600n l=180n\n"
             for i,v in enumerate((.42,.78,.6))]
    def derivatives(instances):
        text = supply + "".join(instances) + ".op\n.measure current i(Vd)\n"
        return gradient(text,geometry=True)["results"]["current"]["derivatives"]
    combined = derivatives(parts)
    assert len(set(combined.values())) == 6
    for part in parts:
        for k,v in derivatives([part]).items():
            assert math.isclose(combined[k],v,rel_tol=1e-10), (k,combined[k],v)

    # Fixed terminal voltages remove the state response. A missing direct
    # charge partial, including Q0 at the initial bias, cannot hide here.
    gate = """Vd d 0 .7
Vg g 0 pwl(0 .25 50p .25 300p .85 500p .85)
M1 d g 0 0 core w=600n l=180n
.model core nmos (level=54 version=4.8.3 vth0=.42)
.tran to=500p maxstep=.25p rtol=2e-4 atol=1e-7
.measure gate i(Vg) integral
"""
    probe = gradient(gate,geometry=True)
    forward = run(args,gate,"--generic")
    assert forward["stats"]["jump_quadratures"] == {"gate":2}
    assert probe["results"]["gate"]["value"] == forward["results"]["gate"]["value"]
    assert set(probe["parameters"]) == {"M1.w","M1.l"}
    for field, value in probe["parameters"].items():
        actual = probe["results"]["gate"]["derivatives"][field]*value
        a,b = [run(args,gate,"--generic",edit=(f"{field}={value*(1+z*STEP):.17g}",))
               for z in (-1,1)]
        ref = (b["results"]["gate"]["value"]-a["results"]["gate"]["value"])/(2*STEP)
        assert abs(ref) > 1e-16 and math.isclose(actual,ref,rel_tol=.001), (actual,ref)

    # Typed requests can combine events and charge from a different
    # hierarchy without reconstructing the derivative in the caller.
    cmd = [args.mirch, "sensitivity", HERE.parent/"mi_device"/"buffer.mi",
           "--experiment", "switching", "--osdi", args.model, "--compact-geometry", "--json",
           "--ask", "delay = elapsed(driver_fall, output_rise)",
           "--ask", "energy = delivered(fin, fin_charge)"]
    typed = json.loads(subprocess.check_output(cmd, timeout=30))
    assert len(typed["numerical_geometry"]) == 6
    for field in typed["parameters"]:
        def partial(name):
            return typed["results"][name]["derivatives"][field]
        assert partial("delay") == partial("output_rise") - partial("driver_fall")
        assert partial("energy") == -.8 * partial("fin_charge")

    # One checked width drives both BSIM4 devices. Request only the
    # affected stencils, then compare every result with fresh trajectories.
    tied = json.loads(subprocess.check_output([*cmd,"--wrt","dut.width"], timeout=30))
    weights = tied["derivative_scope"]["binding"]["field_derivatives"]
    assert weights == {"dut.bn.w":1, "dut.bp.w":2}
    assert set(tied["numerical_geometry"]) == set(weights)
    assert tied["reverse_solves"] == typed["reverse_solves"]
    fresh = [args.mirch, "--generic", *[x for x in cmd[2:] if x != "--compact-geometry"]]
    lo,hi = [json.loads(subprocess.check_output(
        [*fresh,f"dut.width={1+sign*STEP}um"], timeout=30))["results"] for sign in (-1,1)]
    for name, answer in tied["results"].items():
        actual = answer["derivatives"]["dut.width"]*1e-6
        ref = (hi[name]["value"]-lo[name]["value"])/(2*STEP)
        assert math.isclose(actual,ref,rel_tol=.005), (name,actual,ref)
    for unsupported in ("dut.width", "dut.fins"):
        rejected = subprocess.run([args.mirch,"sensitivity",*fresh[2:],"--wrt",unsupported],
                                  capture_output=True, text=True, timeout=30)
        assert rejected.returncode != 0 and json.loads(rejected.stdout)["error"]["code"] == "E_SENSITIVITY"

    # Independent geometry slopes can each be accurate yet lose their
    # leading digits when both sides of a matched pair move together.
    guarded = [args.mirch, "sensitivity", HERE/"cancel.mi", "--osdi", args.model,
               "--compact-geometry", "--json"]
    individual = json.loads(subprocess.check_output(guarded, timeout=30))
    g = individual["results"]["delta"]["derivatives"]
    assert g["left.w"] < -3e4 and g["right.w"] > 3e4
    paired = subprocess.run([*guarded, "--wrt", "width"], capture_output=True, text=True, timeout=30)
    refusal = json.loads(paired.stdout)
    assert paired.returncode and refusal["error"]["code"] == "E_SENSITIVITY", refusal
    assert "combined compact derivatives" in refusal["error"]["message"]

    report = {"steps": full["steps"], "solves": full["reverse_solves"],
              "factors": full["reverse_factors"], "records": []}
    for name, nominal in full["parameters"].items():
        pair = [nominal*(1+s*STEP) for s in (-1,1)]
        references = {"adaptive": []}
        for value in pair:
            r = run(args,DECK,"--generic",edit=(f"{name}={value:.17g}", "tran.maxstep=0.1p",
                                               "tran.rtol=5e-6", "tran.atol=2e-8"))
            references["adaptive"].append({k: x["value"] for k,x in r["results"].items()})
        if args.ngspice:
            for step in ("0.2p","0.1p"):
                references[step] = [ngspice(args,path,name,v,step) for v in pair]
        for key, answer in full["results"].items():
            actual = nominal*answer["derivatives"][name]
            values = {engine:(b[key]-a[key])/(2*STEP) for engine,(a,b) in references.items()}
            report["records"].append(dict(parameter=name,result=key,adjoint=actual,**values))
    if args.report:
        print(json.dumps(report))
    assert len(report["records"]) == 54
    for row in report["records"]:
        assert math.isclose(row["adjoint"],row["adaptive"],rel_tol=.005), row
        if args.ngspice:
            assert math.isclose(row["0.2p"],row["0.1p"],rel_tol=.002), row
            assert math.isclose(row["adjoint"],row["0.1p"],rel_tol=.002), row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("model", type=lambda p:Path(p).resolve())
    parser.add_argument("--ngspice", type=lambda p:Path(p).resolve())
    parser.add_argument("--report", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path/"model.osdi").symlink_to(args.model)
        verify(args,path)


if __name__ == "__main__":
    main()
