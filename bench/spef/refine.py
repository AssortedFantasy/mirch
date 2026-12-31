"""Refine a wire at fixed R and C. Check the near-end ramp, far end and area."""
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


def wire(n, split, fanout):
    # The split changes the algebraic graph while preserving each
    # section's resistance. Only the original taps carry capacitance.
    text = io.StringIO()
    text.write('*SPEF "IEEE 1481-1998"\n*DESIGN "route"\n*DELIMITER :\n'
               f'*R_UNIT 1 OHM\n*C_UNIT 1 FF\n*D_NET w {100*fanout}\n*CONN\n*P a I\n*P tap O\n'
               '*P y O\n*CAP\n')

    # The first section is the parallel combination of all drivers.
    # With identical arms, the response of *each* is unchanged.
    count = 1+fanout*(n-1)

    def tap(k):
        return "a" if not k else "tap" if k == 1 else "y" if k == n else f"w:{k}"

    for k in range(1, count+1):
        load = 100/n*(fanout if k == 1 else 1)
        text.write(f"{k} {tap(k)} {load:.17g}\n")
    text.write("*RES\n")
    for k in range(1, count+1):
        prev = 1 if k > 1 and (k-2) % (n-1) == 0 else k-1
        r = 1000/n/(fanout if k == 1 else 1)
        if split:
            f = .125 + .75*((k*73)%101)/100
            text.write(f"{2*k-1} {tap(prev)} w:{count+k} {r*f:.17g}\n"
                       f"{2*k} {tap(k)} w:{count+k} {r*(1-f):.17g}\n")
        else:
            text.write(f"{k} {tap(prev)} {tap(k)} {r:.17g}\n")
    text.write("*END\n")
    text.seek(0)
    return text


def control(n, width):
    # The eigenvectors are sin(j*theta), j=1..n. The driven end
    # has zero error and the last node sees an open circuit.
    near_lag, far_lag = [], []
    for k in range(n):
        theta = (2*k+1)*math.pi/(2*n+1)
        tau = 100/(2*n*math.sin(theta/2))**2
        weight = 2/(2*n+1)/math.tan(theta/2)
        lag = weight*(-math.expm1(-width/tau))*tau/width
        near_lag.append(math.sin(theta)*lag)
        far_lag.append((-1)**k*math.cos(theta/2)*lag*math.exp(-(100-width)/tau))
    # Integral of input minus output at infinity is the first moment.
    # For n >= 2 and a ramp up to 100 ps, the remaining terms
    # have decayed by at least 59 e-folds at 4 ns.
    return {"near": 1-math.fsum(near_lag), "far": 1-math.fsum(far_lag),
            "area": (4000-width/2-50*(n+1)/n)*1e-12}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("sections", type=int)
    parser.add_argument("--width-ps", type=float, default=10.)
    parser.add_argument("--split", action="store_true")
    parser.add_argument("--fanout", type=int, default=1, help="identical arms behind the first tap")
    parser.add_argument("--exe", type=Path, default=ROOT/"out/mirch")
    parser.add_argument("--save", type=Path)
    parser.add_argument("--timeout", type=float, default=120.)
    args = parser.parse_args()
    n, width = args.sections, args.width_ps
    if n < 2 or not 0 < width <= 100:
        parser.error("need at least two sections and 0 < width <= 100 ps")
    if args.fanout <= 0:
        parser.error("fanout must be positive")
    start = time.perf_counter()
    spef = wire(n, args.split, args.fanout)
    link = read_spef(spef).extract()
    deck = f"""Va a 0 pwl(0 0 {width}p 1)
.tran to=4n
.measure near v(tap) at={width}p
.measure far v(y) at=100p
.measure area v(y) integral
""" + link.subckt() + link.instance({name: name for name in ("a", "tap", "y")})
    if args.save:
        args.save.mkdir(parents=True, exist_ok=True)
        (args.save/"wire.spef").write_text(spef.getvalue())
        (args.save/"wire.cir").write_text(deck)
    launch = time.perf_counter()
    job = subprocess.run([args.exe, "run", "-", "--extract", "--json"], input=deck,
                         capture_output=True, text=True, timeout=args.timeout)
    if job.returncode:
        raise RuntimeError(job.stderr or job.stdout[:800])
    row = json.loads(job.stdout)
    values = {k: v["value"] for k, v in row["results"].items()}
    end = time.perf_counter()
    expected = control(n, width)
    error = max(abs(values[k]-expected[k]) for k in ("near", "far"))
    area = abs(values["area"]-expected["area"])
    print(json.dumps(dict(sections=n, split=args.split, fanout=args.fanout, width_ps=width,
                          method=row["stats"]["method"], dispatch=row["stats"].get("dispatch"),
                          elapsed_s=end-start, solve_s=end-launch, measured=values,
                          reference=expected, worst_V=error, area_Vs=area), allow_nan=False))
    if error > 1e-8 or area > 4e-17:
        raise SystemExit("wire response disagrees with the modal or charge check")


if __name__ == "__main__":
    main()
