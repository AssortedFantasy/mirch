"""Stitch a distributed supply grid, predict rail droop and check recovery."""
import argparse
import io
import json
import math
from pathlib import Path
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"python"))
from mirch.spef import read_spef


def tile(i, j):
    return f"tile{i}_{j}"


def supply(n, hot, pair):
    """Every tile connects to four neighbors. Missing neighbors are rail feeds."""
    rows = ['*SPEF "IEEE 1481-1998"', '*DESIGN "grid"', '*DIVIDER /', '*DELIMITER :',
            '*C_UNIT 1 FF', '*R_UNIT 1 OHM', '*D_NET pad ' + str(500*n*n),
            '*CONN', '*P pad I']
    edges, caps = [], []
    for i in range(1, n+1):
        for j in range(1, n+1):
            node = tile(i, j)+":VDD"
            rows.append(f"*I {node} I *C {i} {j} *D load{hot(i,j)}")
            caps.append(f"{len(caps)+1} {node} 500")
            for x, y in ((i-1, j), (i, j-1), (i+1, j), (i, j+1)):
                if not (1 <= x <= n and 1 <= y <= n):
                    other = "pad"
                elif x+y < i+j:
                    other = tile(x, y)+":VDD"
                else:
                    continue
                edges.append(f"{len(edges)+1} {other} {node} 2")
    body = "\n".join([*rows, "*CAP", *caps, "*RES", *edges, "*END", ""])
    if pair:
        body += body[body.index("*D_NET"):].replace("pad", "ret").replace(":VDD", ":VSS")
    return body


def bisect(a, b, test):
    assert not test(a) and test(b)
    for _ in range(55):
        m = (a+b)/2
        if test(m):
            b = m
        else:
            a = m
    return (a+b)/2


def run(args):
    n = args.size
    if n < 2:
        raise ValueError("use a grid with at least two rows")
    # 2 ohm pitch, 500 fF to ground per cell. All times below in ps.
    current = .5/(n+1)**2
    slow = 1/(8*math.sin(math.pi/(2*(n+1)))**2)
    width, start = slow/8, 5
    off = start+width+4*slow
    stop = off+width+6*slow
    center = (n+1)//2
    now = time.perf_counter()
    def hot(i, j):
        return int(i <= center)+int(j <= center) if args.hot else 0

    levels = (.64, .96, 1.44) if args.hot else (1,)
    text = supply(n, hot, args.return_grid)
    generated = time.perf_counter()
    link = read_spef(io.StringIO(text)).extract().stitch("grid")
    host = ["Vdd pad 0 1"]
    if args.return_grid:
        host.append("Vref ret 0 0")
    ports = "VDD VSS" if args.return_grid else "VDD"
    actual = "pad ret" if args.return_grid else "pad"
    for idx, factor in enumerate(levels):
        draw = current*factor
        host += [f".subckt load{idx} {ports}",
                 f"Icell VDD {'VSS' if args.return_grid else '0'} pulse({.025*draw} {1.025*draw} "
                 f"{start}p {width}p {width}p {4*slow}p {2*stop}p)", f".ends load{idx}"]
    for i in range(1, n+1):
        for j in range(1, n+1):
            host.append(f"X{tile(i,j)} {actual} load{hot(i,j)}")

    def probe(i):
        key = tile(i,i)
        return link.nodes[key+":VDD"]+(","+link.nodes[key+":VSS"] if args.return_grid else "")
    mid, corner = probe(center), probe(1)
    host.extend([f".tran to={stop}p", f".measure low v({mid}) min",
                 f".measure corner v({corner}) at={off}p", f".measure held v({mid}) settled lower=.99",
                 f".measure idle v({mid}) at=0", f".measure full v({mid}) at={off}p"])
    body = "\n".join(host)+"\n"
    if args.save:
        args.save.mkdir(parents=True, exist_ok=True)
        (args.save/"grid.spef").write_text(text)
        (args.save/"grid.inc").write_text(link.deck)
        (args.save/"grid.cir").write_text(body+'.include "grid.inc"\n')
    t = time.perf_counter()
    flags = ["--extract"] if args.method == "extract" else ["tran.method="+args.method]
    proc = subprocess.run([args.exe, "run", "-", "--json", *flags], input=body+link.deck,
                          capture_output=True, text=True, timeout=args.timeout)
    if proc.returncode:
        raise RuntimeError((proc.stderr, proc.stdout[:900]))
    row = json.loads(proc.stdout)
    result = {k: v["value"] for k, v in row["results"].items()}
    elapsed = time.perf_counter()-now

    # Independently diagonalize the Dirichlet square by separation of
    # variables. The uniform load excites only odd sine modes. A
    # hot quadrant breaks both mirror symmetries. Project the actual
    # piecewise-constant load on each axis before combining the axes.
    def modes(i):
        for k in range(1, n+1, 1 if args.hot else 2):
            a = k*math.pi/(n+1)
            total = (math.fsum((1.2 if j <= center else .8)*math.sin(j*a)
                               for j in range(1,n+1)) if args.hot else 1/math.tan(a/2))
            yield 4*math.sin(a/2)**2, 2*math.sin(i*a)*total/(n+1)

    def response(i):
        axis = list(modes(i))
        gain = (4 if args.return_grid else 2)*current
        terms = [(r+s, gain*x*y/(r+s)) for r, x in axis for s, y in axis]

        def ramp(rate, age, derivative):
            if age <= 0:
                return 0
            active = min(age, width)
            rise = -math.expm1(-active*rate)*math.exp(-rate*(age-active))
            return rise/width if derivative else (active-rise/rate)/width

        def voltage(t, derivative=False):
            return (0 if derivative else 1)-math.fsum(
                weight*((0 if derivative else .025)+ramp(rate, t-start, derivative)
                        - ramp(rate, t-off, derivative)) for rate, weight in terms)
        return voltage

    v = response(center)
    peak = bisect(off, off+width, lambda t: v(t, True) > 0)
    held = bisect(off+width, stop, lambda t: v(t) > .99)
    ref = dict(low=v(peak), full=v(off), idle=v(0), corner=response(1)(off), held=held*1e-12)
    error = max(abs(result[k]-ref[k]) for k in ref if k != "held")
    timing = abs(result["held"]/ref["held"]-1)
    print(json.dumps(dict(tiles=n*n, method=row["stats"]["method"], steps=row["stats"]["steps"],
                          measured=result, prediction=ref, worst_V=error, relative_t=timing,
                          generate_s=generated-now, stitch_s=t-generated, elapsed_s=elapsed)))
    if error > 5e-6 or timing > 3e-4:
        raise SystemExit(1)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("size", type=int)
    parser.add_argument("--hot", action="store_true", help="raise the draw in one quadrant")
    parser.add_argument("--return-grid", action="store_true", help="include a distributed return rail")
    parser.add_argument("--save", type=Path)
    parser.add_argument("--exe", type=Path, default=ROOT/"out/mirch")
    parser.add_argument("--method", default="extract", choices=("extract", "auto", "bdf", "sdirk2", "trap"))
    parser.add_argument("--timeout", type=float, default=60)
    run(parser.parse_args())
