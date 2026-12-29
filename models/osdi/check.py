"""Cross-check Mirch OSDI against ngspice 47 and Xyce 7.10.0 level 111."""
import argparse
from itertools import pairwise
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
PINS = "dgse"
WAVE = HERE / "inverter.cir"
# Absolute limits in s, C and V. Refinement must fit within one fifth.
LIMITS = dict(fall_time=1e-13, rise_time=1e-13, charge=5e-18, peak=5e-4, trough=5e-4)


def run(path, cmd, ok=True, *, strict=False):
    # Batch ngspice can override OMP_NUM_THREADS during initialization.
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_THREAD_LIMIT="1", OPENBLAS_NUM_THREADS="1")
    result = subprocess.run(cmd, cwd=path, env=env,
                            capture_output=True, text=True, timeout=30)
    if result.returncode < 0 or ok != (result.returncode == 0):
        raise ValueError(f"{cmd} status {result.returncode} {result.stderr[:600]} {result.stdout[:600]}")
    if strict:
        # Batch ngspice may still produce partial data after a failed command.
        for line in (result.stderr + "\n" + result.stdout).splitlines():
            if re.search(r"(?i)\b(error|warning|aborted)\b|timestep too small", line):
                raise ValueError(f"{cmd} reported {line[:600]}")
    return result.stdout


def solve(args, path, text, *overrides):
    (path / "test.cir").write_text(text)
    result = json.loads(run(path, [args.mirch, "--osdi", args.model, "test.cir", *overrides]))
    if result["status"] != "ok":
        raise ValueError(f"Mirch failed {result}")
    return {k: v["value"] for k, v in result["results"].items()}


def ngspice(args, path, text, commands, *, strict=False):
    # Use a fixed local name. Paths from the command line never enter an
    # interpreter, even if an input path has whitespace or metacharacters.
    (path / "ng.cir").write_text(f"""BSIM-CMG 111.2.1
{text}
.control
pre_osdi ./model.osdi
set num_threads=1
set numdgt=17
{commands}
.endc
.end
""")
    return run(path, [args.ngspice, "-n", "-b", "ng.cir"], strict=strict)


def xyce(args, path, text, suffix=".csv"):
    (path / "x.cir").write_text(f"BSIM-CMG 111.2.1\n{text}\n.end\n")
    output = path / ("x.cir"+suffix)
    output.unlink(missing_ok=True)
    log = run(path, [args.xyce, "x.cir"])
    if "warning" in log.lower() or "BSIM-CMG FINFET v111.2.1" not in log or not output.exists():
        raise ValueError(f"missing Xyce CMG result {log[:500]}")
    return output.read_text().splitlines()


def compare(label, got, expected, limits, fraction=1):
    if set(got) != set(expected) or set(got) != set(limits):
        raise ValueError(f"{label} incomplete results {got} vs {expected}")
    for name, limit in limits.items():
        if not abs(got[name] - expected[name]) <= fraction*limit:
            raise ValueError(f"{label} {name} got {got[name]:.17g}, "
                             f"expected {expected[name]:.17g} ± {fraction*limit:g}")


def bias(args, path, kind, volts, temp, fins, card, geometry=""):
    desc = f"{kind} {volts} temp={temp} NFIN={fins} {card} {geometry}"
    source = "".join(f"V{k} {k} 0 {x}" + (" ac 1" if k == "g" else "") + "\n"
                     for k, x in zip(PINS, volts))
    deck = f""".temp {temp}
{source}M1 d g s e test l=30n nfin={fins}
.model test {kind} (level=111 {card} {geometry})
"""
    op = "".join(f".measure i{k} i(V{k})\n" for k in PINS)
    ac = "".join(f".measure {m}{k} i(V{k}) {m}\n" for k in PINS for m in ("real", "imag"))
    values = solve(args, path, deck+".op\n"+op)
    values.update(solve(args, path, deck+".ac freq=1G\n"+ac))
    limits = {k: 2e-12 + abs(v)*2e-6 for k, v in values.items()}
    polarity = 1 if kind == "nmos" else -1
    ngdeck = deck.replace("M1 d", "N1 d").replace(f"{kind} (level=111", f"bsimcmg_111 (type={polarity}")
    # OpenVAF exposes these as instance parameters. The Xyce source also
    # accepts them on the model card, where Mirch keeps shared geometry.
    if geometry:
        ngdeck = ngdeck.replace(f" {geometry})", ")").replace(f"nfin={fins}", f"nfin={fins} {geometry}")
    probes = "print " + " ".join(f"i(v{k})" for k in PINS)
    log = ngspice(args, path, ngdeck, f"op\n{probes}\nac lin 1 1e9 1e9\n{probes}")
    rows = re.findall(r"^i\(v([dgse])\) = (\S+)$", log, re.M)
    if "".join(k for k, _ in rows) != PINS*2:
        raise ValueError(f"ngspice failed {desc}\n{log[:600]}")
    ng = {"i"+k: float(v) for k, v in rows[:4]}
    for k, pair in rows[4:]:
        ng["real"+k], ng["imag"+k] = map(float, pair.split(","))
    compare(f"ngspice {desc}", values, ng, limits)

    deck = deck.replace(".temp ", ".options device temp=")
    cols = " ".join(f"i(v{k})" for k in PINS)
    dc = xyce(args, path, deck+f".dc Vd {volts[0]} {volts[0]} 1\n"
              f".print dc format=csv precision=17 {cols}")
    cols = " ".join(f"ir(v{k}) ii(v{k})" for k in PINS)
    fd = xyce(args, path, deck+".ac lin 1 1e9 1e9\n"
              f".print ac format=csv precision=17 {cols}", ".FD.csv")
    if len(dc) != 2 or len(fd) != 2:
        raise ValueError(f"bad Xyce row count {desc}")
    names = ["i"+k for k in PINS] + [m+k for k in PINS for m in ("real", "imag")]
    xy = dict(zip(names, map(float, dc[1].split(",") + fd[1].split(",")[1:]), strict=True))
    if args.report:
        print(json.dumps(dict(case=desc, mirch=values, ngspice=ng, xyce=xy)))
    compare(f"Xyce {desc}", values, xy, limits)


def measure(lines, sep=None):
    if lines[0].lower().split(sep) != ["time", "v(out)", "i(vdd)"]:
        raise ValueError(f"bad sample columns {lines[0]}")
    rows = [tuple(map(float, line.split(sep))) for line in lines[1:]]
    if (not rows or rows[0][0] != 0 or not math.isclose(rows[-1][0], 750e-12)
            or not all(math.isfinite(x) for row in rows for x in row)):
        raise ValueError("truncated or nonfinite reference")
    events, area = [], []
    for (t0,v0,i0),(t,v,i) in pairwise(rows):
        if t <= t0:
            raise ValueError(f"unordered reference samples near {t}")
        if v0 > 0.4 >= v or v0 < 0.4 <= v:
            events.append(t0 + (t-t0)*(0.4-v0)/(v-v0))
        area.append((t-t0)*(i0+i)/2)
    if len(events) != 2 or rows[0][1] <= 0.4:
        raise ValueError(f"expected falling then rising edge, got {events}")
    return dict(fall_time=events[0], rise_time=events[1], charge=math.fsum(area),
                peak=max(row[1] for row in rows), trough=min(row[1] for row in rows))


def wave(args, path, fins, card="rdsmod=2", ng_abstol="1e-16", stages=1):
    mirch = WAVE.read_text().replace("rdsmod=2", card)
    if stages > 1:
        # Leave the original output stage and add a feed-forward driver
        # chain. An odd total still gives one falling and one rising edge.
        drivers = []
        gate = "in"
        for i in range(1, stages):
            drivers += [f"Mn{i} y{i} {gate} 0 0 nfinfet l=30n nfin=3",
                        f"Mp{i} y{i} {gate} vdd vdd pfinfet l=30n nfin=5",
                        f"C{i} y{i} 0 1f"]
            gate = f"y{i}"
        mirch = mirch.replace(" out in ",f" out {gate} ")
        mirch = mirch.replace(".tran", "\n".join([*drivers, ".tran"]))
    xy = re.sub(r"(Mp out .* nfin=)5", rf"\g<1>{fins}", mirch.partition(".tran")[0])
    ng = (xy.replace("Mn", "Nn").replace("Mp", "Np")
          .replace("nmos (level=111", "bsimcmg_111 (type=1")
          .replace("pmos (level=111", "bsimcmg_111 (type=-1"))
    cases = []
    for step in ("0.2p","0.1p"):
        time = f".tran {step} 750p 0 {step}\n"
        samples = path / "samples.dat"
        samples.unlink(missing_ok=True)
        ngspice(args, path, ng + ".option method=gear maxord=2 reltol=1e-7 "
                f"abstol={ng_abstol} vntol=1e-9 chgtol=1e-23\n" + time,
                "set wr_singlescale\nset wr_vecnames\nrun\nwrdata samples.dat v(out) i(vdd)")
        reference = measure(samples.read_text().splitlines())
        rows = xyce(args, path, xy+".options timeint method=gear reltol=1e-7 abstol=1e-14\n"
                    +time+".print tran format=csv precision=17 v(out) i(vdd)")
        independent = measure(rows, ",")
        ours = solve(args, path, mirch, f"Mp.nfin={fins}")
        cases.append(dict(mirch=ours, ngspice=reference, xyce=independent))
        mirch = mirch.replace("maxstep=1p rtol=1e-5 atol=1e-8",
                              "maxstep=0.5p rtol=2e-6 atol=2e-9")
    if args.report:
        print(json.dumps(dict(fins=fins, stages=stages, card=card, coarse=cases[0], fine=cases[1])))
    for engine in cases[0]:
        compare(f"{engine} refinement", cases[0][engine], cases[1][engine], LIMITS, 0.2)
        compare(f"{engine} vs Xyce", cases[0][engine], cases[1]["xyce"], LIMITS)
    compare("Mirch vs ngspice", cases[0]["mirch"], cases[1]["ngspice"], LIMITS)


def inspect(args, path):
    text = WAVE.read_text().replace("rdsmod=2", "rdsmod=1 rgatemod=1 rgext=5")
    (path / "internal.cir").write_text(text)
    data = json.loads(run(path,[args.mirch, "--osdi", args.model, "--inspect",
                               "internal.cir", "Mp.nfin=9"]))
    devices = {d["name"]: d for d in data["devices"]}
    for name, fins in (("Mn", 3), ("Mp", 9)):
        d = devices[name]
        nodes = [f"@{name}[{suffix}]" for suffix in ("di","si","ge")]
        card = data["compact_models"][d["model"]]
        if (d["internal_nodes"] != nodes or d["nfin"] != fins or d["level"] != 111
                or card["level"] != 111 or card["version"] != "111.2.1"
                or card["parameters"] != {"rdsmod": 1, "rgatemod": 1, "rgext": 5}):
            raise ValueError(f"bad CMG inspection {d} {card}")


def negative(args, path):
    original = (HERE / "bias.cir").read_text()
    bad = ["type=1", "rdsmod=1.5", "unsupported=3", "nqsmod=1", "shmod=1", "rdsmod=4",
           "ngaa=7", "ngaa=1.5", "tfin=0", "nf=2"]
    cases = [original.replace("rdsmod=2", field) for field in bad]
    cases += [original.replace("nfin=2", field) for field in ("nfin=0", "w=30n")]
    cases += [".model unused pmos (level=111 wrong=1)\n"+original]
    for text in cases:
        (path / "bad.cir").write_text(text)
        run(path, [args.mirch, "--osdi", args.model, "--check", "bad.cir"], ok=False)
    # Isolate the executable from the verified module in its installation.
    # A model supplied beside the deck or in the working directory alone
    # must never activate. Check that the same copy accepts an explicit path.
    isolated = path / "mirch"
    shutil.copy2(args.mirch, isolated)
    (path / "bias.cir").write_text(original)
    run(path, [isolated, "bias.cir"], ok=False)
    run(path, [isolated, "--osdi", args.model, "bias.cir"])
    run(path, [args.mirch, "--osdi", "model.osdi", HERE / "bias.cir"], ok=False)
    run(path, [args.mirch, "--osdi", args.model, "--osdi", args.model, HERE / "bias.cir"], ok=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    for field in ("mirch", "model", "ngspice", "xyce"):
        p.add_argument(field, type=lambda s: Path(s).resolve())
    p.add_argument("--report", action="store_true")
    args = p.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)
        (path / "model.osdi").symlink_to(args.model)
        negative(args,path)
        inspect(args,path)
        bias(args,path,"nmos",(0.7,0.8,0,0),27,2,"rdsmod=2")
        bias(args,path,"pmos",(0.1,0,0.8,0.8),27,4,"rdsmod=2")
        bias(args,path,"nmos",(0.05,0.7,0.4,0),-40,2.5,"rdsmod=0")
        bias(args,path,"pmos",(0.6,0.2,0.8,0.8),125,3,"rdsmod=1")
        bias(args,path,"nmos",(0.7,0.8,0,0),27,3,"rdsmod=1 rgatemod=1 rgext=5")
        for mode, geometry in [(1,"tfin=8n fpitch=50n"), (3,"d=12n"),
                               (5,"ngaa=3 tgaa=5n wgaa=25n tsus=3n hpff=7n")]:
            bias(args,path,"nmos",(0.7,0.8,0,0),27,2,f"rdsmod=2 geomod={mode}",geometry)
        for fins in (5,9):
            wave(args,path,fins)
        # ngspice also stalls at the first ramp of the chain at 1e-16 A.
        wave(args,path,5,ng_abstol="1e-13",stages=9)
        # With six resistive nodes ngspice 47 reports "timestep too small"
        # at the first ramp for abstol <= 1e-14 A. Still refine its time grid.
        wave(args,path,5,"rdsmod=1 rgatemod=1 rgext=5",ng_abstol="1e-13")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, KeyError, subprocess.SubprocessError) as e:
        raise SystemExit(f"CMG checks failed: {e}")
