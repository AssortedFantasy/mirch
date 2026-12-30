"""Optional switched-converter sweep. Emit one JSON row per run."""

import argparse
from concurrent.futures import ThreadPoolExecutor
from itertools import product
import json
import math
from pathlib import Path
import subprocess
import time


DECKS = Path(__file__).resolve().parents[2] / "tests" / "switch"
LIMITS = {"balance_C": 20e-12, "storage_C": 1e-18, "flux_Vs": 20e-12,
          "fly_V": 3e-6, "out_V": 3e-6}


def doubler(ron, roff, stop, delay):
    """Propagate the two capacitor voltages exactly in each switch state."""
    supply, cf, co, load = 3.3, 100e-9, 1e-6, .01
    on, off = 1 / ron, 1 / roff
    y = supply / (1 + 2 * roff * load)
    x = y / 2

    # x = V(a,b), y = V(out). Eliminate the common voltage by summing
    # KCL at a and b. In each phase p and q are the two switch conductances.
    def advance(dt, p, q):
        nonlocal x, y
        total, series = p + q, p*q/(p + q)
        ey = series*supply/(series + load)
        ex = ((p - q)*supply + q*ey)/total
        a, b = -total/(2*cf), q/(2*cf)
        c, d = q/(2*co), -(2*load + q + series)/(2*co)
        # Eigenvalues of the 2x2 dynamics. Avoid loss of the slow
        # pole in the on/off ratio and of small off-phase increments.
        fast = (a + d - math.hypot(a - d, 2*math.sqrt(b*c)))/2
        slow = total*(series + load)/(2*cf*co*fast)
        u, v = x - ex, y - ey
        fx = ((a - slow)*u + b*v)/(fast - slow)
        fy = (c*u + (d - slow)*v)/(fast - slow)
        f, s = math.expm1(fast*dt), math.expm1(slow*dt)
        x += fx*f + (u - fx)*s
        y += fy*f + (v - fy)*s

    # 10 ns edges cross the 0.5 V threshold five ns into each edge.
    now = 0
    for base in range(0, stop, 1000):
        for end, p, q in [(5 + delay, off, off), (465 + delay, on, off),
                          (505, off, off), (965, off, on), (1000, off, off)]:
            then = min(stop, base + end)
            advance((then - now)*1e-9, p, q)
            if then == stop:
                return x, y
            now = then


def cases():
    for ron, roff in product([.01, .1, 1], [1e6, 1e9, 1e12]):
        for stop, delay in product([10000, 10200, 20000, 20200], [0, 10]):
            yield "doubler", dict(ron=ron, roff=roff, stop=stop, delay=delay)
        cards = [(0, 0, 0), (.01, 0, 0), (.1, 100, 0), (.01, 100, 10)]
        for stop, (series, cj, tt) in product([3000, 3200, 10000], cards):
            yield "synchronous", dict(ron=ron, roff=roff, stop=stop, series=series, cj=cj, tt=tt)


def check(deck, params, values):
    # Compare quadrature of independent branch currents to the change
    # in stored charge. Likewise compare volt-seconds to flux linkage.
    v = values
    cap = 1e-6 if deck == "doubler" else 10e-6
    dq = cap * (v["out"] - v["start"])
    errors = {"balance_C": v["feed"] - v["load"] - dq, "storage_C": v["cap"] - dq}
    if deck == "doubler":
        x, y = doubler(**params)
        errors.update(fly_V=v["fly"] - x, out_V=v["out"] - y)
    else:
        # v(sw,out) can use the same endpoint currents as our control.
        area = v["switch_area"] - v["load_area"]
        errors.update(flux_Vs=area - 10e-6*(v["ifinal"] - v["istart"]))
    return errors


def run(exe, refine, case):
    deck, params = case
    suffix = dict(stop="n", delay="n", tt="n", cj="p")
    edits = [f"{k}={v}{suffix.get(k, '')}" for k, v in params.items()]
    source = (DECKS / (deck + ".cir")).read_text()
    if refine:
        source = source.replace(".tran ", ".tran rtol=2.5e-6 atol=2.5e-9 maxstep=2n ")
    row = dict(deck=deck, edits=edits, refine=refine)
    start = time.monotonic()
    try:
        p = subprocess.run([exe, "-", *edits], input=source, text=True, capture_output=True, timeout=90)
        if p.returncode:
            return dict(row, elapsed_s=time.monotonic() - start, error=p.stderr.strip() or "exit " + str(p.returncode))
        result = json.loads(p.stdout)
        values = {k: v["value"] for k, v in result["results"].items()}
        errors = check(deck, params, values)
        failed = [name for name, error in errors.items() if abs(error) > LIMITS[name]]
        # A missed pulse train could pass conservation at rest. These
        # windows all end during startup with net charge and flux gained.
        if not (values["out"] > values["start"] and values["feed"] > values["load"] > 0):
            failed.append("no load delivery")
        if deck == "synchronous" and not values["peak"] >= values["ifinal"] > values["istart"]:
            failed.append("no winding buildup")
        if failed:
            row["error"] = "failed checks: " + ", ".join(failed)
        return dict(row, elapsed_s=time.monotonic() - start, steps=result["stats"]["steps"],
                    measurements=values, errors=errors)
    except (KeyError, ValueError, subprocess.TimeoutExpired) as e:
        return dict(row, elapsed_s=time.monotonic() - start, error=str(e))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", nargs="?", default="out/mirch")
    parser.add_argument("--jobs", type=int, default=1)
    parser.add_argument("--refine", action="store_true")
    args = parser.parse_args()
    failed = False
    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for row in pool.map(lambda case: run(args.exe, args.refine, case), cases()):
            print(json.dumps(row, allow_nan=False), flush=True)
            failed |= "error" in row
    return int(failed)


if __name__ == "__main__":
    raise SystemExit(main())
