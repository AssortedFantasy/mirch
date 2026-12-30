"""Replay the 23 Quetta V2 reports. Count refusals separately from solves."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import json
import math
from pathlib import Path
import subprocess
import tempfile
import time

CASES = Path(__file__).resolve().parent / "cases"
BANDS = {13: (6, "--band 1Meg 2G 31"), 14: (2, "--band 1Meg 1G 61"),
         15: (2, "--band 9.95Meg 10.05Meg 61"), 22: (4, "--band 10Meg 5G 80"),
         23: (2, "--linear 900Meg 1.1G 161")}
# Measurement, target and absolute error budget in SI units. See README.
EXPECTED = {
    3: ("vo", (.2*math.pi)**2, 5e-6), 4: ("vo", .647235770146, 1e-5),
    5: ("io", .209421335922, 3e-6), 6: ("vo", 1.29297173, 2e-5),
    7: ("vo", 11.29594, .0001), 8: ("vo", 18.30747, 2e-5),
    16: ("vy1", .2*math.pi, 1e-12), 17: ("vy1", .748083094674, 3e-7),
    20: ("vo", 12.0899356, 5e-5), 21: ("vo", 10.6849, .0015),
}


def require(ok, message):
    if not ok:
        raise ValueError(str(message)[:500])


def near(label, value, target, budget):
    require(math.isclose(value, target, rel_tol=0, abs_tol=budget),
            f"{label} got {value}, expected {target} ± {budget}")


def check(i, args, work):
    path, = CASES.glob(f"{i:02d}_*.cir")

    def invoke(*cmd, raw=False, refusal=None):
        p = subprocess.run([args.mirch, *cmd, *([] if raw else ["--json"])],
                           cwd=work, text=True, capture_output=True, timeout=args.timeout)
        if refusal:
            code, message = refusal
            row = json.loads(p.stdout)
            require(p.returncode > 0 and row["solve"] == "failed" and
                    row["error"]["code"] == code and message in row["error"]["message"], row)
            return code
        require(p.returncode == 0, p.stderr or p.stdout)
        return p.stdout if raw else json.loads(p.stdout)

    def measure(deck, *flags):
        row = invoke("run", deck, *flags)
        require(row["solve"] == "ok" and row["status"] == "ok", row)
        values = {}
        for name, result in row["results"].items():
            require(result["status"] == "ok", result)
            values[name] = result["value"]
        return values

    if i in BANDS:
        n, band = BANDS[i]
        pins = ["in", "out"] if i in (14, 15) else [f"p{j+1}" for j in range(n)]
        ports = [a for pin in pins for a in ("--port", pin+",0,50")]
        data = work / f"fixture.s{n}p"
        data.write_text(invoke("ports", path, *ports, *band.split(), "--touchstone", raw=True))
        fit = invoke("channel", data, "--ohms", *(["50"]*n),
                     "--max-error", ".03" if i < 20 else ".02", "--dc", "extrapolate")
        require(0 <= fit["gain_bound"] <= 1+fit["passivity_tol"], fit["gain_bound"])
        require(1-2e-8 <= fit["gain_scale"] <= 1, fit["gain_scale"])
        for key in ("fit_error", "validation_error"):
            require(0 <= fit[key] < 5e-8, (key, fit[key]))
        if i == 22:
            # At DC each lane contains eight 0.5 ohm resistors in series.
            near("S21(0)", fit["dc_s"][0][1], 100/104, 1e-9)
            near("cross coupling at DC", fit["dc_s"][0][2], 0, 1e-9)
        return "fit"

    control = work / "control.cir"
    if i in (9, 10):
        code = "E_HB_NEWTON" if i == 9 else "E_HB_ORDER"
        invoke("run", path, refusal=(code, "sampled mean-square gate current"))
        # Intentionally different current partition. Never change the reported deck.
        control.write_text(path.read_text().replace("igcmod=1", "igcmod=1 pigcd=1"))
        key, target = ("vif", .05027779325) if i == 9 else ("v1", .02874322795)
        near(key, measure(control)[key], target, 1e-6)
        return code
    if i == 18:
        code = invoke("run", path, refusal=("E_ANALYSIS", "integration constant"))
        control.write_text(path.read_text().replace("idt(V(in),", "idt(V(in)-V(y),"))
        near("closed integral", measure(control)["vy1"], 1/math.hypot(1, 2*math.pi), 1e-12)
        return code
    if i == 12:
        code = invoke("pss", path, "--warmup", "10n", "--rise", "ip", "1.2", "--probe", "ip",
                      refusal=("E_PSS", "last rising crossing"))
        control.write_text(path.read_text().replace("to=30n", "to=80n").replace("from=10n", "from=60n"))
        late = measure(control)
        for v in ("vmax", "vmin"):
            near(v, late[v], 1.2, .001)
        return code
    if i in (11, 19):
        if i == 11:
            # Use only the local public TT section. Keep the original deck verbatim.
            lib = (args.asap7 / "process.lib").read_text()
            (work / "asap7_tt.inc").write_text(lib.split(".lib TT\n")[1].split(".endl")[0])
            (work / path.name).write_bytes(path.read_bytes())
            row = invoke("pss", work / path.name, "--osdi", args.asap7 / "process.osdi",
                         "--warmup", "10n", "--rise", "ip", ".7", "--probe", "ip")
            period, swing, bias, pins = 1.2465474, .651025, .7, ("ip", "in", "qp", "qn")
            near("quadrature at rising edge", row["states"]["qp"]["start"], .334139, .001)
        else:
            row = invoke("pss", path, "--warmup", "40n", "--period", "1n", "--probe", "vp")
            period, swing, bias, pins = 1, 1.259385, 1.8, ("vp", "vn")
            for name, phase in (("vp", 2.169004), ("vn", 1.323700)):
                near(name, row["states"][name]["start"], phase, .0001)
        for key in ("scaled_residual", "scaled_correction"):
            require(0 <= row[key] <= 1, (key, row[key]))
        near("period (ns)", row["period_s"]*1e9, period, .00005)
        near("swing", row["ripple_pp_v"], swing, .001)
        for pin in pins:
            near(pin, row["states"][pin]["mean"], bias, 2e-5)
        return "periodic"

    if i in (1, 2):
        values = measure(path)
        x, y = values["vx"], values["vy"]
        a, b, offset = (.3, .3, 0) if i == 1 else (.2, .4, .05)
        near("x", x, -a*math.sqrt(max(-y, 1e-6))-offset, 1e-10)
        near("y", y, -b*math.sqrt(max(-x, 1e-6)), 1e-10)
    else:
        key, target, budget = EXPECTED[i]
        near(key, measure(path)[key], target, budget)
        if i in (3, 4, 5):
            for method in ("bdf", "trap", "sdirk2"):
                near(method, measure(path, "tran.method="+method)[key], target, budget)
        if i == 6:
            # On the second gate ramp, correcting the rounded Dd2
            # voltage drop could fail even at a single tick.
            fine = measure(path, "tran.rtol=1e-7", "tran.atol=1e-10", "tran.maxsteps=3000000")
            near("refined forward output", fine[key], 1.292971732, 1e-6)
    return "solved"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch", type=Path)
    parser.add_argument("--asap7", type=Path, help="local public CMG 107 all-corners directory")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--timeout", type=float, default=90)
    parser.add_argument("--case", type=int, action="append", choices=range(1, 24))
    args = parser.parse_args()
    args.mirch = args.mirch.resolve()
    cases = sorted(set(args.case or range(1, 24)))
    if args.asap7:
        args.asap7 = args.asap7.resolve()
    elif 11 in cases:
        if args.case:
            parser.error("Case 11 requires --asap7")
        print("Skipping 11 without --asap7")
        cases.remove(11)

    def replay(i):
        start = time.monotonic()
        try:
            with tempfile.TemporaryDirectory() as tmp:
                result = check(i, args, Path(tmp))
        except (ValueError, IndexError, KeyError, TypeError, OSError, subprocess.TimeoutExpired) as exc:
            print(f"{i:02d} FAIL {exc}", flush=True)
            return "failed"
        print(f"{i:02d} {result} {time.monotonic()-start:.2f}s", flush=True)
        return result

    with ThreadPoolExecutor(args.jobs) as pool:
        results = list(pool.map(replay, cases))
    errors = results.count("failed")
    refusals = sum(s.startswith("E_") for s in results)
    print(f"{len(results)-errors-refusals} solved or fitted, {refusals} expected refusals, {errors} failed")
    return int(errors != 0)


if __name__ == "__main__":
    raise SystemExit(main())
