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
GEOMETRY = {"M1.w", "M1.l", "M2.l", "M2.nfin"}
STEP = .001


def run(args, text, *options, fail=False, edit=()):
    cmd = [args.mirch, *options, "--osdi", args.model, "-", *edit]
    p = subprocess.run(cmd, input=text, capture_output=True, text=True, timeout=30)
    if (p.returncode != 0) != fail:
        raise ValueError(f"{cmd} {p.stderr[:500]} {text[:200]}")
    return json.loads(p.stdout)


def ngspice_wave(args, path, circuit, analysis, name, value):
    # Modify one field of the source text, then bind a fresh device card.
    key, field = name.split(".")
    lines = circuit.splitlines()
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
{analysis}
.control
pre_osdi ./model.osdi
set num_threads=1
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
                          env=dict(os.environ, OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1",
                                   OPENBLAS_NUM_THREADS="1"))
    if proc.returncode or not data.exists() or "warning" in proc.stderr.lower():
        raise ValueError(proc.stderr[:500] + proc.stdout[:500])
    return [tuple(map(float,row.split())) for row in data.read_text().splitlines()]


def ngspice(args, path, name, value, step):
    # Integrate on an independent Gear grid.
    analysis = f""".options method=gear maxord=2 reltol=1e-6 vntol=1e-8 abstol=1e-12 chgtol=1e-21 klu
.tran {step} 600p 0 {step}"""
    wave = ngspice_wave(args, path, DECK.partition(".tran")[0], analysis, name, value)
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

    plain = run(args, DECK, "sensitivity", "--json", "--no-compact-geometry")
    full = gradient(DECK)
    assert full == gradient(DECK,geometry=True)
    assert full["derivative_scope"]["continuous_nfin"]
    assert not plain["numerical_geometry"]
    assert set(full["numerical_geometry"]) == GEOMETRY
    assert set(plain["parameters"]) == PASSIVES
    assert set(full["parameters"]) == PASSIVES | GEOMETRY
    assert full["reverse_factors"] <= 2*full["steps"]+1 < full["reverse_solves"]
    for key,r in plain["results"].items():
        g = full["results"][key]
        assert g["value"] == r["value"]
        assert all(g["derivatives"][k] == v for k,v in r["derivatives"].items())

    # One trajectory and the same reverse factors for dimension and
    # threshold partials. Compare the latter to separately stepped solves.
    both = run(args,DECK,"sensitivity","--json","--compact-geometry","--delvto")
    assert both["numerical_delvto"] == ["M1.delvto", "M2.delvto"]
    assert both["reverse_factors"] == full["reverse_factors"]
    for field in both["numerical_delvto"]:
        h = .0002
        lo,hi = [run(args,DECK,"--generic",edit=(f"{field}={x}",))["results"] for x in (-h,h)]
        for name, observation in both["results"].items():
            actual = observation["derivatives"][field]
            ref = (hi[name]["value"]-lo[name]["value"])/(2*h)
            assert math.isclose(actual,ref,rel_tol=.0005), (field,name,actual,ref)

    # An automatic bin cut may swap the device card on opposite sides.
    # Keep ordinary RLC gradients, refuse a fixed-card geometry derivative.
    cut = DECK.replace(".model planar nmos (", ".model planar.1 nmos (wmin=470n wmax=2u lmin=1n lmax=1u ")
    cut += ".model planar.2 nmos (level=54 wmin=1n wmax=470n lmin=1n lmax=1u vth0=.6)\n"
    available = gradient(cut)
    assert set(available["parameters"]) == PASSIVES | GEOMETRY - {"M1.w"}
    assert "bin boundary" in available["refused_geometry"]["M1.w"]
    assert "M1.w" not in available["numerical_geometry"]
    assert all("M1.w" not in r["derivatives"] for r in available["results"].values())
    for key in ("Rpull.r", "M1.l", "M2.nfin"):
        narrow = run(args, cut, "sensitivity", "--json", "--wrt", key.lower())
        assert narrow["numerical_geometry"] == ([key] if key in GEOMETRY else [])
        assert narrow["parameters"] == {key: available["parameters"][key]}
        assert "refused_geometry" not in narrow
        for label, value in narrow["results"].items():
            assert value["derivatives"] == {key: available["results"][label]["derivatives"][key]}
    for key in ("M1.w", "M2.w", "M1.nfin"):
        bad = run(args, cut, "sensitivity", "--json", "--wrt", key, fail=True)
        assert key in bad["error"]["message"] and "results" not in bad
    fixed = run(args,cut,"sensitivity","--json","--delvto")
    assert fixed["numerical_delvto"] == both["numerical_delvto"]
    assert set(fixed["numerical_geometry"]) == GEOMETRY - {"M1.w"}
    bad = gradient(cut,geometry=True,fail=True)
    assert bad["error"]["code"] == "E_SENSITIVITY" and "results" not in bad

    assert "M1.w" in bad["error"]["message"] and "bin boundary" in bad["error"]["message"]
    # Interior and pinned references agree with the unbinned trajectory.
    interior = cut.replace("470n lmin", "450n lmin").replace("wmin=470n", "wmin=450n")
    for source in (interior, interior.replace("0 planar w=", "0 planar.1 w=")):
        assert gradient(source, geometry=True)["results"] == full["results"]

    # Reverse declaration order under ngspice47 gives the first card
    # priority to just below 471 nm. It spans the printed 470 nm edge.
    first = ".model ch.1 nmos level=54 wmin=100n wmax=470n lmin=100n lmax=1u vth0=.4"
    second = ".model ch.2 nmos level=54 wmin=470n wmax=2u lmin=100n lmax=1u vth0=.6"
    rule = ".bins ch ngspice47"
    device = "M1 d d 0 0 ch w=470n l=180n"
    def probe(*lines, failure=None):
        text = "\n".join(["Vd d 0 .9", *lines, ".op", ".measure id i(Vd)", ""])
        r = gradient(text, geometry=True, fail=bool(failure))
        if failure:
            assert r["error"]["code"] == "E_SENSITIVITY" and failure in r["error"]["message"], r
            assert "results" not in r
        else:
            return r["results"]
    selected = probe(rule, second, first, device)
    assert selected == probe(first.replace("wmax=470n","wmax=1u"), device.replace("ch ", "ch.1 "))
    assert selected != probe(rule, first, second, device)
    probe(rule, second, first, device.replace("470n", "470.98n"), failure="bin boundary")
    probe(first, device.replace("470n", "100n"), failure="no geometry bin")
    probe(first, device.replace("ch ", "ch.1 "), failure="wmax")
    # Guard before reusing a setup prepared for an automatic reference.
    probe(rule, second, first, device, device.replace("M1", "M2").replace("ch ", "ch.1 "),
          failure="M2.w")
    # Even the finer plus step jumps over this narrow overlap.
    sliver = second.replace("470n", "440.001n").replace("2u", "440.002n")
    probe(first, sliver, device.replace("470n", "440n"), failure="overlapping geometry bins")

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
    # With no leakage the integral into the source equals Qg(0)-Qg(T).
    # Obtain both endpoints from static bias, independent of any time grid.
    def stored(*edit, start=.25, end=.85):
        def charge(v):
            text = gate.split(".tran")[0].replace(gate.splitlines()[1], f"Vg g 0 {v}") + ".op\n"
            bias = run(args,text,"bias","--json",edit=edit)
            return bias["devices"]["M1"]["terminals"]["g"]["q"]
        return charge(start)-charge(end)

    expected = stored()
    assert expected < -1e-15
    forward = run(args,gate,"--generic",edit=("tran.method=sdirk2",))
    assert forward["stats"]["method"] == run(args,gate)["stats"]["method"] == "sdirk2"
    assert math.isclose(forward["results"]["gate"]["value"], expected, rel_tol=2e-7)
    for flags, edit in [(("--stage-charge",), ()), ((), ("tran.method=bdf",))]:
        projected = run(args,gate,*flags,edit=edit)
        assert math.isclose(projected["results"]["gate"]["value"], expected, rel_tol=2e-7)
    reverse = gate.replace("maxstep=.25p", "maxstep=20p").replace(
        "Vg g 0 pwl(0 .25 50p .25 300p .85 500p .85)", "Vg 0 g pwl(0 -.25 50p -.25 300p -.85 500p -.85)")
    for sign, text in [(1,gate), (-1,reverse)]:
        probe = gradient(text,geometry=True)
        result = probe["results"]["gate"]
        assert math.isclose(result["value"], sign*expected, rel_tol=1e-9), result
        assert set(probe["parameters"]) == {"M1.w","M1.l"}
        for field, value in probe["parameters"].items():
            actual = result["derivatives"][field]*value
            a,b = [stored(f"{field}={value*(1+z*STEP):.17g}") for z in (-1,1)]
            ref = sign*(b-a)/(2*STEP)
            assert abs(ref) > 1e-16 and math.isclose(actual,ref,rel_tol=1e-5), (actual,ref)

    # Clip both ends inside the ramp. Only complete steps get both stage
    # weights. A second observation must leave the full integral unchanged.
    window = gate + ".measure part i(Vg) integral from=125.111p to=256.222p\n"
    both = gradient(window,geometry=True)["results"]
    assert math.isclose(both["gate"]["value"], expected, rel_tol=1e-9)
    for field, value in (("M1.w",600e-9), ("M1.l",180e-9)):
        def part(z):
            return stored(f"{field}={value*(1+z*STEP):.17g}",
                          start=.25+.6*(125.111-50)/250, end=.25+.6*(256.222-50)/250)
        assert math.isclose(both["part"]["value"],part(0),rel_tol=1e-6)
        assert math.isclose(both["part"]["derivatives"][field]*value,
                            (part(1)-part(-1))/(2*STEP),rel_tol=2e-5)

    # Typed requests can combine events and charge from a different
    # hierarchy without reconstructing the derivative in the caller.
    cmd = [args.mirch, "sensitivity", HERE.parent/"mi_device"/"buffer.mi",
           "--experiment", "switching", "--osdi", args.model, "--compact-geometry", "--json",
           "--ask", "delay = elapsed(driver_fall, output_rise)",
           "--ask", "energy = delivered(fin, fin_charge)"]
    typed = json.loads(subprocess.check_output(cmd, timeout=30))
    assert len(typed["numerical_geometry"]) == 8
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
    def widths(h, *controls):
        return [json.loads(subprocess.check_output(
            [*fresh,f"dut.width={1+sign*h}um",*controls], timeout=30))["results"]
            for sign in (-1,1)]

    # Width ±1 nm changes the receiver's 1.91 fC charge by just 24 zC
    # between endpoints. A few ppm of mesh error can bury the difference.
    # Check ordinary forward accuracy separately. Resolve the derivative
    # on two BDF grids, then halve the width edit on the finer grid.
    ordinary = widths(STEP)
    previous = {}
    for step, h in ((".125ps", STEP), (".0625ps", STEP), (".0625ps", STEP/2)):
        lo, hi = widths(h, "tran.method=bdf", f"tran.maxstep={step}",
                        "tran.rtol=1e-7", "tran.atol=.1nV")
        for name, answer in tied["results"].items():
            if h == STEP:
                for coarse, refined in zip(ordinary, (lo, hi)):
                    a, b = coarse[name]["value"], refined[name]["value"]
                    assert math.isclose(a,b,rel_tol=3e-5), (name,step,a,b)
            ref = (hi[name]["value"]-lo[name]["value"])/(2*h)
            slopes = previous.setdefault(name, {"adjoint": answer["derivatives"]["dut.width"]*1e-6})
            for method, actual in slopes.items():
                assert math.isclose(actual,ref,rel_tol=.005), (name,method,actual,step,h,ref)
            slopes[step,h] = ref
    for field in ("dut.width", "dut.fins"):
        narrow = [args.mirch,"sensitivity",*fresh[2:],"--wrt",field]
        selected = json.loads(subprocess.check_output(narrow, timeout=30))
        if field == "dut.width":
            assert selected == tied
        else:
            assert selected["numerical_geometry"] == ["dut.fn.nfin"]
            for name, row in selected["results"].items():
                assert row["derivatives"][field] == typed["results"][name]["derivatives"]["dut.fn.nfin"]
        rejected = subprocess.run([*narrow,"--no-compact-geometry"],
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
    assert len(report["records"]) == 60
    for row in report["records"]:
        assert math.isclose(row["adjoint"],row["adaptive"],rel_tol=.005), row
        if args.ngspice:
            assert math.isclose(row["0.2p"],row["0.1p"],rel_tol=.002), row
            assert math.isclose(row["adjoint"],row["0.1p"],rel_tol=.002), row


def check_extrema(args):
    # The inductive supply droops, then recovers. The small positive
    # bounce is especially sensitive to a moving time grid. Rebind and
    # reselect all four extrema on either side of each device edit.
    text = DECK.partition(".measure bias")[0] + """.measure high v(out) max
.measure low v(out) min
.measure trough v(supply) min
.measure bounce v(supply) max
"""
    for field, nominal in (("M2.nfin", 2), ("M1.w", 470e-9)):
        def gradient(step):
            return run(args, text, "sensitivity", "--json", "--wrt", field,
                       edit=(f"tran.maxstep={step}",))["results"]

        # The adjoint differentiates the value at the winning grid knot.
        # Check that derivative at the original time and independently
        # check convergence to the moving peak on a refined grid. The
        # fin edit moves the supply peak by only 27 nV on a 1.2 V rail.
        sampled, refined = gradient(".05p"), gradient(".0125p")
        probes = text
        for key, row in sampled.items():
            node = "out" if key in ("high", "low") else "supply"
            probes += f".measure fixed_{key} v({node}) at={row['extremum_at']:.17g}\n"
        # A smooth sampled maximum can miss by O(dt²), amplified by
        # 1/h in the finite difference. Refine time first, then shrink
        # the perturbation. Keep dt²/h bounded on the coarser grid.
        previous = {}
        for step, h in ((".025p", 4*STEP), (".0125p", 4*STEP), (".0125p", STEP)):
            lo, hi = [run(args, probes, "--generic",
                          edit=(f"tran.maxstep={step}", f"{field}={nominal*(1+s*h):.17g}"))["results"]
                      for s in (-1,1)]
            for prefix, rows in (("fixed_", sampled), ("", refined)):
                for key, row in rows.items():
                    name = prefix + key
                    ref = (hi[name]["value"]-lo[name]["value"])/(2*h*nominal)
                    slopes = previous.setdefault(name, {"adjoint": row["derivatives"][field]})
                    for method, slope in slopes.items():
                        assert math.isclose(slope,ref,rel_tol=.005), (
                            field,name,method,slope,step,h,ref)
                    slopes[step,h] = ref


def check_reversal(args, path):
    """Narrow the bias stencil at the intrinsic drain, including hidden contacts."""
    model = ".model n nmos (level=54 version=4.8.3 vth0=.32 u0=.05 rsh=15)\n"
    (path/"card.inc").write_text(model)
    deck = path/"bias.mi"
    for squares in (0, 1):
        deck.write_text(f"""models cards from "card.inc"
net d, g
drain = V(d, 0, 1uV, ac=1V)
gate = V(g, 0, 1V)
dut = MOS(d=d, g=g, s=0, b=0, model=cards.n, w=1.1um, l=180nm, nrd={squares}, nrs={squares})
tone = ac(freq=1GHz)
re = real(tone.i(drain.p))
im = imag(tone.i(drain.p))
""")
        for v in (-1e-6, 1e-6):
            cmd = [args.mirch, "sensitivity", "--json", "--wrt", "drain.value", deck, f"drain.value={v}V"]
            g = json.loads(subprocess.check_output(cmd, timeout=15))["results"]
            h = 1e-7
            raw = [subprocess.check_output(
                [args.mirch, "--generic", deck, f"drain.value={v+s*h}V"], timeout=15)
                for s in (-1,1)]
            a, b = [json.loads(x)["results"] for x in raw]
            for name in ("re", "im"):
                dy = g[name]["derivatives"]["drain.value"]
                ref = (b[name]["value"]-a[name]["value"])/(2*h)
                assert math.isclose(dy, ref, rel_tol=2e-6), (squares, v, name, dy, ref)


def check_compact_crossover(args, divider):
    text = divider.replace("bias 1k", "bias 800").replace(
        "Rload vdd d 5k", "Rload vdd d 12k\nCload d 0 200f"
    ).replace("v(d)", "v(0,d)")
    def crossover(*edit):
        # Independent forward solves bracket |return ratio| = 1.
        lo, hi = 1e8, 4e8
        def forward(f):
            return run(args, text, "--generic", edit=(*edit, f"ac.freq={f:.17g}"))["results"]
        assert forward(lo)["mag"]["value"] > 1 > forward(hi)["mag"]["value"]
        for _ in range(38):
            f = (lo+hi)*.5
            point = forward(f)
            if point["mag"]["value"] > 1:
                lo = f
            else:
                hi = f
        return f, 180+point["ph"]["value"]

    f, margin = crossover()
    g = run(args, text, "sensitivity", "--json", "--compact-geometry", "--delvto",
            edit=(f"ac.freq={f:.17g}",))
    mag, ph = g["results"]["mag"], g["results"]["ph"]
    assert math.isclose(mag["value"], 1, abs_tol=1e-10)
    assert math.isclose(ph["value"]+180, margin, abs_tol=1e-10)
    for key, h in [("M1.w", 2e-10), ("M1.delvto", 1e-5)]:
        nominal = g["parameters"][key]
        df = -mag["derivatives"][key]/mag["frequency_derivative"]
        fixed = ph["derivatives"][key]
        moving = fixed + ph["frequency_derivative"]*df
        a, b = [crossover(f"{key}={nominal+s*h:.17g}") for s in (-1,1)]
        assert math.isclose(df, (b[0]-a[0])/(2*h), rel_tol=2e-5)
        assert math.isclose(moving, (b[1]-a[1])/(2*h), rel_tol=2e-5)
        if key == "M1.w":
            assert fixed*moving < 0


def ngspice_ac(args, path, deck, name, value, freq):
    f = value if name == "ac.freq" else freq
    analysis = f""".options reltol=1e-9 vntol=1e-10 abstol=1e-15 klu
.ac lin 1 {f:.17g} {f:.17g}"""
    row, = ngspice_wave(args, path, deck.partition(".ac ")[0], analysis, name, value)
    actual, ro, io, rc, ic, _, supply = row
    assert math.isclose(actual, f)
    return dict(mag=math.hypot(ro-rc, io-ic), phase=math.degrees(math.atan2(io-ic, ro-rc)),
                supply=supply, out=ro)


def check_compact_ac(args, path):
    """Include hidden nodes, nonzero source potential, and a differential AC output."""
    text = DECK.partition(".tran")[0].replace(
        "Vg gate 0 pwl(0 .31 100p .31 280p .95 800p .95)", "Vg gate 0 .55 ac 1"
    ).replace("M2 col gate 0 0 ", "Rsource fin_source 0 1k\nM2 col gate fin_source 0 ")
    text += """.ac freq=170Meg
.measure mag v(out,col) mag
.measure phase v(out,col) phase
.measure supply i(Vs) imag
.measure out v(out) real
"""

    def gradient(deck, *options, fail=False):
        return run(args, deck, "sensitivity", "--json", *options, fail=fail)

    def compare(deck, freq, external=False):
        full = gradient(deck, "--compact-geometry")
        plain = gradient(deck)
        assert full["reverse_factors"] == plain["reverse_factors"] == 2
        assert full["reverse_solves"] == plain["reverse_solves"]
        for name, r in plain["results"].items():
            assert r["value"] == full["results"][name]["value"]
            for field, x in r["derivatives"].items():
                assert full["results"][name]["derivatives"][field] == x
        # Cold, independently re-elaborated operating point and forward
        # phasor on both sides of every perturbation.
        for field, nominal in {**full["parameters"], "ac.freq": freq}.items():
            h = 1e-4
            a, b = [run(args, deck, "--generic", edit=(f"{field}={nominal*(1+s*h):.17g}",))
                    for s in (-1, 1)]
            if external:
                lo, hi = [ngspice_ac(args, path, deck, field, nominal*(1+s*h), freq) for s in (-1,1)]
            for name, r in full["results"].items():
                dy = r["frequency_derivative"] if field == "ac.freq" else r["derivatives"][field]
                ref = (b["results"][name]["value"] - a["results"][name]["value"])/(2*h)
                assert math.isclose(nominal*dy, ref, rel_tol=.0002, abs_tol=1e-9*abs(r["value"])), (
                    field, name, nominal*dy, ref)
                if external:
                    ref = (hi[name] - lo[name])/(2*h)
                    assert math.isclose(nominal*dy, ref, rel_tol=.0002), (field, name, nominal*dy, ref)
        return full

    mixed = compare(text, 170e6, external=args.ngspice)
    assert set(mixed["parameters"]) == PASSIVES | GEOMETRY | {"Rsource.r"}
    assert mixed["derivative_scope"]["numerical_compact_bias"]
    bounded = text.replace("level=54", "level=54 wmin=470n")
    allowed = gradient(bounded)
    assert set(allowed["parameters"]) == set(mixed["parameters"]) - {"M1.w"}
    assert "wmin" in allowed["refused_geometry"]["M1.w"]
    assert "wmin" in gradient(bounded, "--wrt", "M1.w", fail=True)["error"]["message"]
    for key in ("M1.l", "M2.nfin", "Rsource.r"):
        narrow = gradient(bounded, "--wrt", key)
        for label, value in narrow["results"].items():
            assert value["derivatives"] == {key: mixed["results"][label]["derivatives"][key]}
    shift = gradient(text, "--delvto")
    assert set(shift["numerical_delvto"]) == {"M1.delvto", "M2.delvto"}
    for field in shift["numerical_delvto"]:
        a, b = [run(args, text, "--generic", edit=(f"{field}={s*1e-5}",)) for s in (-1,1)]
        for name, r in shift["results"].items():
            ref = (b["results"][name]["value"] - a["results"][name]["value"])/2e-5
            assert math.isclose(r["derivatives"][field], ref, rel_tol=.0002), (name, field, ref)

    # No AC current in R1 or R2. Their entire influence comes through
    # the bias dependence of the MOS current and charge Jacobians.
    divider = """Vcc vdd 0 1.2
R1 vdd bias 1k
R2 bias 0 1k
E1 gate source bias 0 1
Vin source 0 0 ac 1
Rload vdd d 5k
M1 d gate 0 0 n w=1u l=150n
.model n nmos(level=54 vth0=.42 version=4.8.3)
.ac freq=100Meg
.measure mag v(d) mag
.measure ph v(d) phase
"""
    check_compact_crossover(args,divider)
    g = compare(divider, 1e8)["results"]["mag"]["derivatives"]
    assert g["R1.r"] == -g["R2.r"] and g["R1.r"] < -.002

    # Exact zero drain bias, with a perturbation that reverses Vds.
    kink = """Vp high 0 .3
Vn low 0 -.3
Rp high drain 1k
Rm low drain 1k
Vin gate 0 .8 ac 1
M1 drain gate 0 0 n w=1u l=150n
.model n nmos(level=54 vth0=.42 version=4.8.3)
.ac freq=100Meg
.measure r v(drain) real
"""
    bad = gradient(kink, fail=True)
    assert bad["error"]["code"] == "E_SENSITIVITY" and "results" not in bad
    assert "compact AC" in bad["error"]["message"]


def check_gate_contacts(args):
    # An insulated gate draws no DC current through any number of
    # contacts. A shunt on the outer pin makes the input a divider.
    for shunt, expected in (("", None), ("Rx g 0 1meg", 1001000)):
        for mode in range(4):
            deck = f"""Vs rail 0 1.2
Vg x 0 .7
Rs x g 1k
{shunt}
Rl rail y 1k
Mamp y g 0 0 ch w=10u l=100n nf=4
.model ch nmos level=54 version=4.8.3 rgatemod={mode} vth0=.4 toxm=2.5n u0=.035 vsat=120k
.tf v(y) Vg
"""
            result = run(args,deck,"run","--json",fail=expected is None)["results"]
            if expected is None:
                assert result["rin"]["status"] == "zero_conductance", result
            else:
                assert math.isclose(result["rin"]["value"],expected,rel_tol=1e-10), result
            if mode == 0:
                reference = result
            for name in ("gain","rout"):
                assert math.isclose(result[name]["value"],reference[name]["value"],rel_tol=1e-10), result


def check_gate_tunneling(args):
    # Check the reverse sweep against independent geometry edits with
    # fresh adaptive grids. End just beyond the measured crossing.
    deck = """Vcc r 0 1.2
Vg x 0 pulse(0 1.2 200p 50p 50p 2n 5n)
Mp y x r r p w=2u l=100n
Mn y x 0 0 n w=1u l=100n
.model n nmos level=54 version=4.8.3 vth0=.4 toxm=2.5n u0=.035 vsat=120k igcmod=1
.model p pmos level=54 version=4.8.3 vth0=-.4 toxm=2.5n u0=.012 vsat=100k igcmod=1
C1 y 0 20f
.tran to=400p maxstep=.1p rtol=1e-6 atol=1e-9
.measure edge v(y) fall=1 level=.6
"""
    grad = run(args,deck,"sensitivity","--compact-geometry","--json")
    for key in ("Mp.l","Mp.w","Mn.l","Mn.w"):
        x = grad["parameters"][key]
        values = [run(args,deck,"run","--json",edit=(f"{key}={x*f:.17g}",))["results"]["edge"]["value"]
                  for f in (.998,1.002)]
        ref = (values[1]-values[0])/(.004*x)
        actual = grad["results"]["edge"]["derivatives"][key]
        assert math.isclose(actual,ref,rel_tol=.005), (key,actual,ref)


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
        check_compact_ac(args, path)
        check_reversal(args, path)
        check_extrema(args)
        check_gate_contacts(args)
        check_gate_tunneling(args)


if __name__ == "__main__":
    main()
