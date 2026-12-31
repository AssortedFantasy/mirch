"""Check nonuniform, coupled RC transient voltages against a dense modal solution."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
import json
import random
import subprocess
import numpy as np


def test(seed):
    rng = random.Random(seed)
    n = rng.randint(*args.nodes)
    # kOhm, fF, ps. One driver per tree. Coupling can dominate the shunts.
    g = np.zeros((n,n))
    c = np.zeros((n,n))
    deck = ["V1 src 0 pulse(0 1 10p 10p 10p 2n 5n)"]
    drive = np.zeros(n)
    plates = np.zeros(n)
    for i in range(n):
        r = 10 ** rng.uniform(-3, .3)
        shunt = 10 ** rng.uniform(-2, 1.3)
        c[i,i] += shunt
        g[i,i] += 1/r
        if i < 2:
            other = "src" if i == 0 else "0"
            if i == 0:
                drive[i] += 1/r
        else:
            j = rng.randrange(i)
            other = f"n{j}"
            g[i,j] -= 1/r
            g[j,i] -= 1/r
            g[j,j] += 1/r
        deck += [f"R{i} n{i} {other} {r*1e3}", f"C{i} n{i} 0 {shunt*1e-15}"]
        if i:
            j = rng.randrange(i)
            link = 10 ** rng.uniform(-2, 1)
            c[i,i] += link
            c[j,j] += link
            c[i,j] -= link
            c[j,i] -= link
            deck.append(f"Cm{i} n{i} n{j} {link*1e-15}")

    if args.mesh:
        # Keep both improvements independent. The second root is
        # resistively terminated, so DC output is no longer a copy
        # of the input. Add chords at multiple depths.
        for i in [1, *rng.sample(range(2,n), (n-2)//4)]:
            j = rng.randrange(i)
            r = 10 ** rng.uniform(-3, .3)
            deck.append(f"Rx{i} n{i} n{j} {r*1e3}")
            g[i,i] += 1/r
            g[j,j] += 1/r
            g[i,j] -= 1/r
            g[j,i] -= 1/r
    if args.plates:
        deck.append("V2 0 ext pwl(0 0 10p 0 20p .75)")
        for i in rng.sample(range(n), n//3+1):
            value = 10 ** rng.uniform(-2, 1.4)
            shunt = rng.choice(("src", "ext"))
            c[i,i] += value
            plates[i] += value*(1 if shunt == "src" else -.75)
            deck.append(f"Cx{i} {shunt} n{i} {value*1e-15}")

    # Transform C v' + G v = drive * ramp + plates * ramp' to scalar modes.
    l = np.linalg.cholesky(c)
    li = np.linalg.inv(l)
    rate, basis = np.linalg.eigh(li @ g @ li.T)
    assert rate.min() > 0
    modes = li.T @ basis
    steady = modes.T @ drive / rate
    injection = modes.T @ plates
    assert np.max(np.abs(modes @ steady - np.linalg.solve(g, drive))) < 1e-6

    deck.append(".tran to=200p")
    expected = {}
    for t in (11, 15, 20, 21, 30, 60, 180):
        width = min(t - 10, 10)
        x = width*rate
        # Error left over from a unit ramp, followed by free decay.
        lag = -np.expm1(-x)/x*np.exp(-rate*(t-10-width))
        v = modes @ ((width/10)*(steady*(1-lag)+injection*lag))
        for node in range(0, n, args.stride):
            name = f"e{node}t{t}"
            deck.append(f".measure {name} v(n{node}) at={t}p")
            expected[name] = v[node]
    body = "\n".join(deck) + "\n.end\n"
    rows = []
    for method in args.methods:
        flag = "--extract" if method == "extract" else "tran.method="+method
        proc = subprocess.run([args.mirch, "run", "-", "--json", flag],
                              text=True, capture_output=True, input=body, timeout=30)
        row = json.loads(proc.stdout)
        if proc.returncode:
            print(seed, method, row.get("error"), flush=True)
            return
        error, probe = max((abs(row["results"][k]["value"]-float(v)), k) for k,v in expected.items())
        rows.append((error,probe,seed,row["stats"]["method"],row["stats"]["steps"]))
    return rows, len(expected)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("mirch", type=Path)
    cli.add_argument("--mesh", action="store_true", help="add resistive chords and a load")
    cli.add_argument("--plates", action="store_true", help="add prescribed capacitor plates")
    cli.add_argument("--count", type=int, default=128)
    cli.add_argument("--jobs", type=int, default=1)
    cli.add_argument("--nodes", type=int, nargs=2, metavar=("MIN", "MAX"), default=(3, 20))
    cli.add_argument("--stride", type=int, default=1, help="measure every Nth receiver")
    cli.add_argument("--methods", nargs="+", choices=("auto", "bdf", "trap", "sdirk2", "extract"),
                     default=["auto", "sdirk2"])
    args = cli.parse_args()
    with ThreadPoolExecutor(args.jobs) as pool:
        records = list(pool.map(test, range(args.count)))
    valid = [r for r in records if r]
    print(len(valid), "paired cases,", sum(n for _,n in valid), "probes")
    for index, method in enumerate(args.methods):
        for actual in sorted({r[index][3] for r,_ in valid}):
            group = [r[index] for r,_ in valid if r[index][3] == actual]
            print(len(group), method, "solves via", actual, "worst (V, probe, seed, method, steps)",
                  max(group), "total steps", sum(row[-1] for row in group))
    if len(valid) != args.count or any(r[0][0] > 1e-5 for r,_ in valid):
        raise SystemExit(1)
