"""Replay the 25 reported Yotta commands, then check selected electrical invariants."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

CASES = Path(__file__).resolve().parent / "cases"
METHODS = {3: ("trap", "sdirk2"), 4: ("sdirk2",), 16: ("trap",),
           17: ("sdirk2",), 18: ("sdirk2",)}
BANDS = {9: "100k 100Meg 61", 10: "100k 2G 61", 11: "1k 2G 41",
         12: "1k 5G 41", 24: "1Meg 5G 51"}
# Regression landmarks in SI units, with absolute budgets. See README for
# the comparisons establishing these values and the limits of each check.
EXPECTED = {
    1: dict(vo=(8.846851, .0002)), 2: dict(vo=(4.191388, .0002)),
    3: dict(vo=(10.244517, .001)), 4: dict(vo=(8.673960, .0002)),
    6: dict(vd1=(.230921, .00005)), 7: dict(fund=(.00303461, 2e-6), im3=(.01039537, 2e-6)),
    8: dict(vif_lo=(0, 1e-12), vif_hi=(0, 1e-12)),
    13: dict(vo=(7.506530, .0002)), 14: dict(vo=(7.506530, .0002)),
    15: dict(vo=(.518808, .0002)), 16: dict(vo=(-.175648, .0002)),
    17: dict(io=(.454941, .00005)), 18: dict(vo=(69.371677, .001)),
    19: dict(il=(5.249716, .0002)), 20: dict(vmax=(5, .0001)),
    21: dict(vo=(-.09, 1e-12)),
}


def require(ok, detail):
    if not ok:
        raise ValueError(str(detail)[:500])


def near(label, value, target, budget):
    require(math.isclose(value, target, rel_tol=0, abs_tol=budget),
            f"{label} got {value}, expected {target} ± {budget}")


def check(i, method, args, work):
    path, = CASES.glob(f"{i:02d}_*.cir")

    def invoke(*cmd, raw=False, error=None):
        proc = subprocess.run([args.mirch, *cmd, *([] if raw else ["--json"])],
                              cwd=work, capture_output=True, text=True, timeout=args.timeout)
        if error:
            require(proc.returncode == 1, proc.stderr or proc.stdout)
            detail = json.loads(proc.stdout)["error"]
            require(detail["code"] == error, detail)
            return detail["message"]
        require(proc.returncode == 0, proc.stderr or proc.stdout)
        return proc.stdout if raw else json.loads(proc.stdout)

    if i in BANDS:
        n = {11: 3, 12: 4}.get(i, 2)
        pins = ["in", "out"] if n == 2 else [f"p{j+1}" for j in range(n)]
        ports = [arg for pin in pins for arg in ("--port", pin+",0,50")]
        data = invoke("ports", path, *ports, "--band", *BANDS[i].split(), "--touchstone", raw=True)
        touchstone = work / f"fixture.s{n}p"
        touchstone.write_text(data)
        fit = invoke("channel", touchstone, "--ohms", *(["50"]*n),
                     "--max-error", ".02" if n == 2 else ".03", "--dc", "extrapolate")
        require(fit["gain_bound"] <= 1 + fit["passivity_tol"], fit["gain_bound"])
        for key in ("fit_error", "validation_error"):
            require(fit[key] < (.003 if i == 24 else 1e-7), (key, fit[key]))
        return

    if i in (5, 23):
        pin, ns, pp, amps = (("ip", 1.216483, 1.48608, .0049) if i == 5 else
                             ("op", 1.047832, 1.84134, .0029))
        for level in (("1.8", "2.1") if i == 5 else ("1.8",)):
            data = invoke("pss", path, "--warmup", "10n", "--rise", pin, level, "--probe", pin)
            for key in ("scaled_residual", "scaled_correction"):
                require(0 <= data[key] <= 1, (key, data[key]))
            near("period (ns)", data["period_s"]*1e9, ns, .00005)
            near("swing (V)", data["ripple_pp_v"], pp, .001)
            states = data["states"]
            # Inductor volt-second balance, then whole-circuit current balance.
            for node in (("ip", "in", "qp", "qn") if i == 5 else ("op", "on")):
                near(node, states[node]["mean"], 1.8, 2e-5)
            current = states["i(Vdd)"]["mean"]
            if i == 23:
                current += states["i(Vtune)"]["mean"]
            near("total supply (A)", current, -amps, 2e-8)
            if i == 5 and level == "1.8":
                near("quadrature at rising edge", states["qp"]["start"], states["qp"]["min"], .005)
        return

    def measure(deck, *flags, expected=None):
        data = invoke("run", deck, *([f"tran.method={method}"] if method else []), *flags)
        if method:
            require(data["stats"]["method"] == method, data["stats"]["method"])
        results = data["results"]
        for name, (target, budget) in (expected or EXPECTED[i]).items():
            require(results[name]["status"] == "ok", results[name])
            near(name, results[name]["value"], target, budget)
        return {key: result["value"] for key, result in results.items()}

    if i == 22:
        # Compare magnitudes across two independent discretizations. The
        # time origin differs by a quarter cycle between sine and cosine.
        message = invoke("run", path, error="E_HB_ORDER")
        require("v5" in message, message)
        source = path.read_text()
        transient = work / "settled.cir"
        transient.write_text(source.split(".hb freq=")[0].replace("tone(0 3 10Meg 0)", "sin(0 3 10Meg)")
                             + ".tran 20p 2u\n.four 10Meg v(out)\n.end\n")
        spectrum = invoke("run", transient)["results"]["four.v(out)"]["harmonics"]
        ref = {row["order"]: row["magnitude"] for row in spectrum}
        near("fundamental", ref[1], .2762502, 2e-6)
        near("fifth", ref[5], .17634456, 2e-6)
        fine = work / "fine.cir"
        fine.write_text(source.replace("harmonics=15", "harmonics=127"))
        measure(fine, expected={f"v{h}": (ref[h], 3e-6) for h in (1, 5)})
        return

    measure(path)

    def extra(lines):
        deck = work / "observed.cir"
        deck.write_text(path.read_text().replace(".end", lines + ".end"))
        return measure(deck)

    if i in (1, 15):
        common, ratio = ("dcat", .02) if i == 1 else ("rect", .025)
        queries = ("v(s1)", "v(s2)", f"v({common},out)", "i(Ls1)", "i(Ls2)", "i(Lo)")
        times = ("11.01n", "2.2317u", "5.011u", "58u")
        values = extra("".join(f".measure p{j}_{k} {q} at={t}\n" for j, t in enumerate(times)
                               for k, q in enumerate(queries)))
        for j, t in enumerate(times):
            a, b, v, l1, l2, lo = (values[f"p{j}_{k}"] for k in range(len(queries)))
            near(f"KCL at {t} (A)", lo+l1-l2, 0, 1e-9)
            near(f"differentiated KCL at {t} (V)", a+b+ratio*v, 0, 1e-5)
        if i == 1:
            measure(path, "tran.rtol=1e-7", "tran.atol=1e-10")
    elif i in (13, 14):
        # The supplied loops both saturate. Raise the setpoint to exercise
        # active control and independently express ddt(error) using KCL.
        active = path.read_text().replace("Vref ref 0 5.0", "Vref ref 0 10.8")
        active = active.replace(".end", ".measure duty15 v(duty) at=15u\n.end")
        deck = work / "active.cir"
        deck.write_text(active)
        targets = dict(vo=(10.022186 if i == 13 else 9.973434, .0002),
                       duty15=(.33774 if i == 13 else .28895, .0002))
        direct = measure(deck, expected=targets)
        if i == 13:
            control = active.replace("L1 sw out 50u", "L1 sw mid 50u\nVsense mid out 0")
            control = control.replace("ddt(v(err))", "((v(out)/10-i(Vsense))/22u)")
            require("Vsense" in control and "ddt(" not in control, "missing KCL control")
            deck.write_text(control)
            other = measure(deck, expected=targets)
            near("PID vs capacitor KCL (V)", direct["vo"], other["vo"], 1e-5)
    elif i == 16:
        tight = ("tran.rtol=1e-6", "tran.atol=1e-9")
        normal = measure(path, *tight)
        reverse = work / "reversed.cir"
        reverse.write_text(path.read_text().replace("Cr hb r1", "Cr r1 hb"))
        swapped = measure(reverse, *tight)
        near("capacitor reversal (V)", normal["vo"], swapped["vo"], 1e-6)
    elif i == 19:
        values = extra("".join(f".measure p{j} i(Lload) at={t}m\n"
                               for j, t in enumerate((3, 5, 8.5, 20))))
        for j, (amps, budget) in enumerate(((0, 3e-6), (5.01028, .0002), (.66914, .0002), (0, 1e-7))):
            near(f"load {j} (A)", values[f"p{j}"], amps, budget)
    elif i == 20:
        values = extra(".measure r5 v(c1) rise=5 level=2.5\n.measure r6 v(c1) rise=6 level=2.5\n")
        near("rise 5 (s)", values["r5"], 111.07106e-6, 10e-9)
        near("rise 6 (s)", values["r6"], 142.06662e-6, 10e-9)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout", type=float, default=120)
    parser.add_argument("--case", type=int, action="append", choices=range(1, 25))
    args = parser.parse_args()
    args.mirch = args.mirch.resolve()
    tasks = [(i, method) for i in args.case or range(1, 25) for method in METHODS.get(i, (None,))]

    def replay(task):
        i, method = task
        start = time.monotonic()
        label = f"{i:02d}" + (f" {method}" if method else "")
        try:
            with tempfile.TemporaryDirectory() as tmp:
                check(i, method, args, Path(tmp))
        except (ValueError, KeyError, TypeError, OSError, subprocess.TimeoutExpired) as exc:
            print(f"{label} FAIL {exc}", flush=True)
            return False
        print(f"{label} ok {time.monotonic()-start:.2f}s", flush=True)
        return True

    with ThreadPoolExecutor(args.jobs) as pool:
        passed = sum(pool.map(replay, tasks))
    print(f"{passed}/{len(tasks)} passed")
    return int(passed != len(tasks))


if __name__ == "__main__":
    raise SystemExit(main())
