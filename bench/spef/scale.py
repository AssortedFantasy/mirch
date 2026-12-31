"""Many four-wire buses. Check random differential retrievals against a ladder series."""
import argparse
import gzip
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "python"))
from mirch.spef import read_spef


def label(bank, lane):
    return f"bank{bank}/lane[{lane}]"


def generate(args):
    """One ring per bank. Even lanes have both copies of the outgoing couplings."""
    n = args.segments
    opener = gzip.open if args.path.suffix == ".gz" else open
    with opener(args.path, "xt", encoding="utf-8") as f:
        f.write('*SPEF "IEEE 1481-1998"\n*DESIGN "ring_bus"\n*DIVIDER /\n*DELIMITER :\n'
                '*C_UNIT 1 FF\n*R_UNIT 1 OHM\n*NAME_MAP\n')
        for i in range(4*args.banks):
            f.write(f"*{i+1} {label(i//4, i%4)}\n")
        for bank in range(args.banks):
            for lane in range(4):
                here = 4*bank+lane+1
                names = [f"*{here}:{s}" for s in ["D", *range(1, n), "Q"]]
                lines = [f"*D_NET *{here} {12*n}:{18*n}:{24*n}", "*CONN",
                         f"*I {names[0]} O", f"*I {names[n]} I"]
                lines.extend(f"*N {names[j]} *C {j} {here}" for j in range(1, n))
                lines.append("*CAP")
                for j in range(1, n+1):
                    y = names[j]
                    suffix = "Q" if j == n else str(j)
                    right = 4*bank+(lane+1)%4+1
                    lines.append(f"{j} {y} 8:10:12")
                    lines.append(f"{n+j} {y} *{right}:{suffix} 2:4:6")
                    if lane % 2:
                        lines.append(f"{2*n+j} {y} *{here-1}:{suffix} 2:4:6")
                lines.append("*RES")
                lines.extend(f"{j} {names[j-1]} {names[j]} 80:100:120" for j in range(1, n+1))
                f.write("\n".join(lines)+"\n*END\n")


def prediction(n, column, elapsed):
    # The transverse alternating mode gives ground + 4*mutual
    # at each tap. Longitudinal modes have a fixed input and open end.
    rc = (80 + 20*column) * (16 + 10*column) * 1e-15
    terms = []
    for k in range(n):
        theta = (2*k+1)*math.pi/(2*n+1)
        rate = 4*math.sin(theta/2)**2/rc
        # Sum of sin(j*theta), j=1..n, is cot(theta/2)/2.
        scale = 2*math.sin(n*theta)/((2*n+1)*math.tan(theta/2))
        terms.append(scale * math.exp(-rate*elapsed)*(-math.expm1(-rate*1e-11))/(rate*1e-11))
    return 1 - math.fsum(terms)


def check(args):
    rng = random.Random(args.seed)
    column = ("min", "typ", "max").index(args.corner)
    t0 = time.perf_counter()
    with read_spef(args.path, corner=args.corner) as data:
        opened = time.perf_counter()-t0
        banks = len(data.nets)//4
        n = len(data.nets[label(0, 0)].resistors)
        assert data.mirrors == banks*2*n
        elapsed = n*(n+1)*.5 * (80+20*column)*(16+10*column)*1e-15
        expected = prediction(n, column, elapsed)
        query = 0.
        worst = 0.
        methods = set()
        for i in range(args.queries):
            start = time.perf_counter()
            bank = (0 if i == 0 else banks-1 if i == 1 else rng.randrange(banks))
            lane = rng.randrange(4)
            center = label(bank, lane)
            neighbors = data.neighbors(center)
            assert set(neighbors) == {label(bank, (lane+d)%4) for d in (-1, 1)}
            assert all(math.isclose(c, n*(2+column*2)*1e-15) for c in neighbors.values())
            net = data.extract(center, hops=2)
            assert net.nets == tuple(label(bank, j) for j in range(4))
            assert len(net.components) == 12*n
            pins = {label(bank, j)+":D": ("hi" if j%2 == 0 else "lo") for j in range(4)}
            pins.update({label(bank, j)+":Q": f"y{j}" for j in range(4)})
            deck = net.subckt()+net.instance(pins)
            query += time.perf_counter()-start
            if i >= args.solves:
                continue
            sample = 2e-11+elapsed
            period = 4*sample
            deck += (f"Va hi 0 pulse(0 1 10p 10p 10p {period} {2*period})\n"
                     f"Vb lo 0 pulse(1 0 10p 10p 10p {period} {2*period})\n"
                     f".tran to={2*sample}\n")
            deck += "".join(f".measure q{j} v(y{j}) at={sample}\n" for j in range(4))
            p = subprocess.run([args.exe, "run", "-", "--extract", "--json"], input=deck,
                               capture_output=True, text=True, timeout=60)
            if p.returncode:
                raise RuntimeError((bank, p.stderr, p.stdout[:500]))
            row = json.loads(p.stdout)
            methods.add(row["stats"]["method"])
            for j in range(4):
                measured = row["results"][f"q{j}"]["value"]
                delta = abs(measured-(1-expected if j%2 else expected))
                if not delta < 1e-7:
                    raise AssertionError((bank, j, delta, measured, expected))
                worst = max(worst, delta)
    print(json.dumps(dict(banks=banks, segments=n, corner=args.corner, records=14*banks*n,
                          queries=args.queries, solves=min(args.solves, args.queries),
                          methods=sorted(methods), expected_V=expected, max_error_V=worst,
                          open_s=opened, query_s=query, total_s=time.perf_counter()-t0)))


def positive(text):
    n = int(text)
    if n < 1:
        raise argparse.ArgumentTypeError("expected a positive integer")
    return n


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    commands = cli.add_subparsers(required=True)
    gen = commands.add_parser("generate")
    gen.add_argument("path", type=Path)
    gen.add_argument("--banks", type=positive, default=1000)
    gen.add_argument("--segments", type=positive, default=12)
    gen.set_defaults(run=generate)
    test = commands.add_parser("check")
    test.add_argument("path", type=Path)
    test.add_argument("--queries", type=positive, default=200)
    test.add_argument("--solves", type=positive, default=10)
    test.add_argument("--seed", type=int, default=723)
    test.add_argument("--corner", choices=("min", "typ", "max"), default="typ")
    test.add_argument("--exe", type=Path, default=ROOT/"out/mirch")
    test.set_defaults(run=check)
    options = cli.parse_args()
    options.run(options)
