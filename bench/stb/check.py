"""Validate bilateral STB against a loaded two-port, a regulator and optional ngspice models."""
import argparse
import cmath
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))


def require(ok, why):
    if not ok:
        raise ValueError(why)


def close(a, b, where, rtol=2e-8, atol=1e-10):
    require(abs(a-b) <= atol + rtol*abs(b), f"{where} expected {b}, got {a}")


class Study:
    def __init__(self, binary, report):
        self.binary = binary.resolve()
        self.report = report

    def solve(self, path, *args, fields=(), probe="Vloop", band=("1k", "1G", "61")):
        cmd = [self.binary, "stb", "--json", path, "--band", *band, *args]
        if probe:
            cmd.extend(["--probe", probe])
        for field in fields:
            cmd.extend(["--wrt", field])
        self.report["requested"] += 1
        p = subprocess.run(cmd, text=True, capture_output=True, timeout=30)
        require(not p.returncode and not p.stderr, p.stderr or p.stdout[:300])
        r = json.loads(p.stdout)
        require(r["solve"] == r["status"] == "ok" and len(r["points"]) == int(band[-1]), p.stdout[:300])
        self.report["solved"] += 1
        return r

    def slopes(self, path, fields, **kwargs):
        r = self.solve(path, fields=fields, **kwargs)
        worst = 0
        for name, value in fields.items():
            def edited(delta):
                return self.solve(path, f"{name}={value+delta}", **kwargs)["phase_margin_deg"]
            step = 1e-4 * value
            estimate = (edited(step)-edited(-step))/(2*step)
            actual = r["phase_margin_gradient"][name]
            close(actual, estimate, name, 2e-5)
            worst = max(worst, abs(actual/estimate-1))
        return r, worst


def summary(r):
    return {key: r[key] for key in ("unity_hz", "phase_margin_deg", "phase_crossover_hz",
                                     "gain_margin_db", "polarity", "dc_status")}


def compare_points(r, target, tolerance):
    worst = 0
    for point in r["points"]:
        hz = point["hz"]
        expected = target(hz)
        actual = complex(point["real"], point["imag"])
        close(actual, expected, f"{hz} Hz", tolerance, 1e-12)
        close(point["mag"], abs(actual), "magnitude")
        close(point["db"], 20*math.log10(abs(actual)), "dB")
        close(point["phase_deg"], math.degrees(cmath.phase(actual)), "phase")
        worst = max(worst, abs(actual-expected)/abs(expected))
    return worst


def regulator(study):
    # Two voltage-buffered lead dividers, a finite-gain error integrator
    # and the loaded LC plant. The series of ideal buffers blocks reverse gain.
    def target(hz, gm):
        s = 2j*math.pi*hz

        def lead(c):
            return (1+s*9000*c)/(10+s*9000*c)

        return gm/(1e-6+s*1e-10)*lead(1e-9)*lead(1e-10)/(1+(.25+s*10e-6)*(.25+s*10e-6))

    deck = HERE / "regulator.cir"
    params = dict(band=("1", "1Meg", "91"))
    base, slope_error = study.slopes(deck, {"Cc.c": 1e-9, "Rz.r": 9e3}, **params)
    error = 0
    for gm in (.3e-3, .8e-3, .001, .003):
        r = base if gm == .8e-3 else study.solve(deck, f"gm={gm}", **params)
        error = max(error, compare_points(r, lambda f: target(f, gm), 2e-9))
        u, p = target(r["unity_hz"], gm), target(r["phase_crossover_hz"], gm)
        close(abs(u), 1., "unity")
        close(r["phase_margin_deg"], math.degrees(cmath.phase(-u)), "PM")
        require(p.real < 0, "wrong phase crossover")
        close(p.imag, 0, "negative real axis")
        close(r["gain_margin_db"], -20*math.log10(abs(p)), "GM")
        require((r["phase_margin_deg"] < 0) == (gm == .003), "wrong phase margin sign")
    return dict(**summary(base), max_relative_error=error, max_gradient_relative_error=slope_error,
                gradients=base["phase_margin_gradient"])


def bilateral(study, work):
    # Reverse source plus a feedthrough capacitor spanning the two ports.
    # A series-only measurement, a sign reversal or ignoring reverse gain all fail here.
    path = work / "bilateral.cir"
    cards = """* Loaded two-port
Gf out 0 fb 0 9m
Gr fb 0 out 0 1m
R1 out 0 2k
R2 fb 0 2k
C1 out 0 1u
Cgd out fb 50n
Vloop out fb 0
Iac 0 out 0 ac 123
.ac freq=1k
.measure x v(out) mag
.end
"""

    def target(hz):
        s = 2j*math.pi*hz
        return (.01-s*1e-7)/(.001+s*1.1e-6)

    worst = 0
    for pins in ("out fb", "fb out"):
        path.write_text(cards.replace("Vloop out fb", f"Vloop {pins}"))
        r = study.solve(path, band=("1", "1Meg", "101"))
        worst = max(worst, compare_points(r, target, 1e-9))
        close(r["dc_return_ratio"], 10., "DC")
        close(abs(target(r["unity_hz"])), 1., "bilateral unity")
        require(r["gain_margin_db"] is None and r["phase_status"] == "none_in_band", "invented GM")
        require(r["stats"]["factors"] == r["stats"]["ac_evaluations"]+1, "AC factor not shared")
    return dict(**summary(r), max_relative_error=worst)


def modes(study, work):
    path = work / "pair.cir"
    path.write_text("""* Coupled symmetric halves
Vp op fp 0
Vn on fn 0
Gp op 0 fp 0 8m
Gn on 0 fn 0 8m
Gpn op 0 fn 0 2m
Gnp on 0 fp 0 2m
Rp op 0 1k
Rn on 0 1k
Cp op 0 1u
Cn on 0 1u
.ac freq=1k
.measure out v(op,on) mag
.end
""")
    for mode, gain in (([], 6), (["--common-mode"], 10)):
        r = study.solve(path, "--diff-probe", "Vp,Vn", *mode, probe=None, band=("10", "10k", "21"))
        compare_points(r, lambda hz: gain/(1+2j*math.pi*hz*.001), 1e-9)
        close(r["phase_margin_deg"], 180-math.degrees(math.acos(1/gain)), "modal PM")
    return True


def reference(work, ngspice, cards, probe, legacy):
    """Recover open two-port Y from two independent closed-loop ngspice tests."""
    data = []
    for volts, amps in ((.25, .001), (-1., .00025)):
        # Mixed drives, with the current applied at the opposite terminal
        # to Mirch's shunt drive. Preserve both the DC short and source bias.
        row = f"{probe} out fb 0"
        require(cards.count(row) == 1, "unexpected probe card")
        test = cards.replace(row, f"{row} ac {volts}\nIpert 0 fb 0 ac {amps}")
        (work / "part.cir").write_text(test + ".option klu gmin=1e-16 reltol=1e-8 abstol=1e-15\n.end\n")
        mode = "set ngbehavior=ltpsa" if legacy else ""
        (work / "ac.cir").write_text(f"""* Independently extract the two-port
.control
{mode}
set numdgt=17
set wr_singlescale
source part.cir
ac dec 10 1k 1G
wrdata wave v(out) v(fb) i({probe})
quit
.endc
.end
""")
        p = subprocess.run([ngspice, "-n", "-b", "ac.cir"], cwd=work, capture_output=True,
                           env=dict(os.environ, HOME=str(work), OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"),
                           text=True, timeout=30)
        log = p.stdout + p.stderr
        bad = re.search(r"(?im)^.*(?:error:|warning:|fatal|aborted|unknown parameter).*$", log)
        require(not p.returncode and not bad, bad[0] if bad else log[:400])
        samples = []
        for line in (work / "wave").read_text().splitlines():
            f, a, b, c, d, e, g = map(float, line.split())
            vp, vn, branch = complex(a, b), complex(c, d), complex(e, g)
            close(vp-vn, volts, "ngspice series drive", 1e-6)
            samples.append((f, vp, vn, -branch, branch+amps))
        require(len(samples) == 61, "incomplete reference AC sweep")
        data.append(samples)
    ratio = []
    for left, right in zip(*data, strict=True):
        f, a, c, e, g = left
        hz, b, d, h, k = right
        close(hz, f, "ngspice sweep")
        # Y = I V^-1. The shared determinant cancels in the ratio.
        require(abs(a*d-b*c) > 0, "linearly dependent terminal excitations")
        ratio.append((f, ((h*a-e*b)+(g*d-k*c))/((e*d-h*c)+(k*a-g*b))))
    return ratio


def real_case(study, work, ngspice, name, root):
    work.mkdir()
    if name == "sky130":
        from bench.pdk import ota
        (work / "pr").symlink_to(root.resolve() / "pr")
        (work / "tt").mkdir()
        (work / "tt/process.inc").write_text(ota.skyfamily.library(root, "tt", ota.DEVICES))
        native = ota.deck("tt", "closed")
        raw = ota.deck("tt", "closed", reference=True).split(".control")[0].replace(".9 ac 1", ".9")
        deck = work / "ota.cir"
        deck.write_text(native)
        probe = "Vfb"
        r, error = study.slopes(deck, {"Cc.c": .8e-12, "Rz.r": 2000., "M1.w": 8e-6, "M1.l": .5e-6},
                                 probe=probe)
        result = dict(max_gradient_relative_error=error, gradients=r["phase_margin_gradient"])
    else:
        from bench.macromodel import modern, run
        filename, digest = (run.MODEL, run.SHA) if name == "TL072" else ("OPA1611.LIB", modern.PARTS["OPA1611.LIB"][0])
        data = (root/filename).read_bytes()
        require(hashlib.sha256(data).hexdigest() == digest, f"unexpected {filename} digest")
        (work / filename).write_bytes(data)
        raw = f"""* Follower with a 100 pF load
Vp vp 0 5
Vn vn 0 -5
Vsig inp 0 0
Xbuf inp fb vp vn out {name}
Vloop out fb 0
Rload out 0 1k
CL out 0 100p
.include {filename}
"""
        deck = work / "follower.cir"
        deck.write_text(raw + ".ac freq=1k\n.measure x v(out) mag\n.end\n")
        probe = "Vloop"
        r = study.solve(deck, "--legacy")
        result = {}
    expected = reference(work, ngspice, raw, probe, name != "sky130")

    def target(hz):
        f, t = expected[round(10*math.log10(hz/1e3))]
        close(f, hz, "grid")
        return t

    require(r["dc_status"] == "ok" and r["polarity"] == "negative", "unresolved DC feedback")
    result.update(summary(r))
    result["max_relative_error"] = compare_points(r, target, 2e-5)
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    cli.add_argument("--json", action="store_true")
    cli.add_argument("--sky130", type=Path, help="pinned SKY130 cache")
    cli.add_argument("--macromodels", type=Path, help="ngspice examples/optran/models")
    cli.add_argument("--ngspice", type=Path)
    args = cli.parse_args()
    report = dict(requested=0, solved=0, errors=[], verified=False)
    start = perf_counter()
    study = Study(args.mirch, report)
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        jobs = {"regulator": lambda: regulator(study), "bilateral": lambda: bilateral(study, work),
                "modes": lambda: modes(study, work)}
        if args.sky130 or args.macromodels:
            from bench.refpaths import ngspice_executable
            ng = ngspice_executable(cli, args.ngspice)
            if args.sky130:
                jobs["sky130"] = lambda: real_case(study, work/"sky130", ng, "sky130", args.sky130)
            if args.macromodels:
                for part in ("TL072", "OPA1611"):
                    jobs[part] = lambda part=part: real_case(study, work/part, ng, part, args.macromodels)
        for name, job in jobs.items():
            try:
                report[name] = job()
            except (OSError, ValueError, TypeError, KeyError, subprocess.TimeoutExpired) as exc:
                report["errors"].append(f"{name} {exc}")
    report["seconds"] = perf_counter() - start
    report["verified"] = not report["errors"] and report["solved"] == report["requested"]
    if args.json:
        print(json.dumps(report, allow_nan=False))
    elif not report["verified"]:
        print(*report["errors"], sep="\n", file=sys.stderr)
    return int(not report["verified"])


if __name__ == "__main__":
    sys.exit(main())
