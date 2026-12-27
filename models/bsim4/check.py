"""Exercise the optional BSIM4 adapter with and without an ngspice reference."""

import argparse
from math import fsum, isclose, isnan, nan, pi
import os
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory


HERE = Path(__file__).resolve().parent
TERMINALS = "dgsb"
BIASES = [(1, 1, 0, 0), (0.2, 0.4, 0, -0.2), (0.9, 0.1, 0, 0),
          (0, 1, 0.3, 0), (0.3, 0.85, 0.1, -0.2), (0.2, 0, 0.7, 0.1)]


def compare(label, observed, expected, atol, rtol=1e-9):
    if not isclose(observed, expected, abs_tol=atol, rel_tol=rtol):
        raise ValueError(f"{label} got {observed:.17g}, expected {expected:.17g}, "
                         f"atol {atol:g}, rtol {rtol:g}")


def run_probe(directory, params, vectors):
    data = "".join(" ".join(map(str, v)) + "\n" for v in [params, *vectors])
    result = subprocess.run([directory / "probe"], input=data, text=True,
                            capture_output=True, cwd=directory, timeout=10)
    if result.returncode:
        raise ValueError(f"probe exited {result.returncode} for {params} {result.stderr}")
    rows = [list(map(float, row.split())) for row in result.stdout.splitlines()]
    if len(rows) != len(vectors) or any(len(row) != 40 for row in rows):
        raise ValueError(f"incomplete result for {params}")
    return rows


def ngspice(directory, engine, params, v, k):
    p, w, l, temp, vt, u = params
    deck = ["BSIM4 terminal drive", f".temp {temp}",
            f"m1 d g s b nch w={w} l={l}",
            f".model nch {'p' if p else 'n'}mos level=54 version=4.8.3"
            + ("" if isnan(vt) else f" vth0={vt} u0={u}")]
    deck += [f"v{a} {a} 0 dc {v[j]} ac {int(k == j)}" for j, a in enumerate(TERMINALS)]
    probes = "print " + " ".join(f"i(v{a})" for a in TERMINALS)
    deck += [".control", "set numdgt=17", "op", probes,
             "ac lin 1 1e9 1e9", probes, ".endc", ".end"]
    (directory / "test.cir").write_text("\n".join(deck) + "\n")
    result = subprocess.run([engine, "-n", "-b", "test.cir"], capture_output=True,
                            cwd=directory, env=dict(os.environ, OMP_NUM_THREADS="1"),
                            timeout=10, text=True)
    values = re.findall(r"^i\(v([dgsb])\) = (\S+)$", result.stdout, re.M)
    if result.returncode or "".join(a for a, _ in values) != TERMINALS * 2:
        raise ValueError(f"reference failure for {params} {v}\n{result.stdout}{result.stderr}")
    # Each source supplies its device terminal. Its positive current points
    # into the source, so negate the reading for current into the transistor.
    for r in range(4):
        real, imag = map(float, values[4+r][1].split(","))
        yield -float(values[r][1]), -real, -imag / (2*pi*1e9)


def check(directory, params, engine):
    vectors = [tuple(1-x for x in v) if params[0] else v for v in BIASES]
    base = run_probe(directory, params, vectors + vectors[::-1])
    fresh = run_probe(directory, params, vectors[::-1])
    if base != fresh[::-1] + fresh:
        raise ValueError(f"bias-history dependence for {params}")
    for v, row in zip(vectors, base):
        label = f"{params} at {v}"
        for n, quantity in enumerate(("I", "Q")):
            compare(f"{label} sum {quantity}", fsum(row[n:8:2]), 0, (1e-17, 1e-28)[n])
        for k, pin in enumerate(TERMINALS):
            if engine:
                for r, (i, g, c) in enumerate(ngspice(directory, engine, params, v, k)):
                    name = f"{label} {TERMINALS[r]} drive {pin}"
                    compare(f"{name} I", row[2*r], i, 1e-16)
                    idx = 8 + 8*r + 2*k
                    compare(f"{name} G", row[idx], g, 1e-16)
                    compare(f"{name} C", row[idx+1], c, 1e-26)
            for h in (1e-5, 5e-6):
                pair = [[x + sign*h*(j == k) for j, x in enumerate(v)] for sign in (1, -1)]
                plus, minus = run_probe(directory, params, pair)
                for n in range(8):
                    fd = (plus[n] - minus[n]) / (2*h)
                    name = f"{label} d{'IQ'[n%2]}({TERMINALS[n//2]})/dV({pin}) h={h}"
                    compare(name, row[8 + 8*(n//2) + 2*k + n%2], fd,
                            (1e-13, 1e-22)[n%2], 1e-5)


def check_diagnostics(directory):
    # Trigger the upstream width checker and make sure the adapter cannot
    # write bsim4.out or contaminate the caller's standard output.
    probe = directory / "probe"
    for w, status in [(1e-10, 0), (-1, 2), (1e300, 4)]:
        result = subprocess.run([probe], input=f"0 {w} {w} 27 0.45 0.05\n1 1 0 0\n",
                                cwd=directory, capture_output=True, text=True, timeout=10)
        if (result.returncode != status or
                (status and result.stdout) or
                (not status and ("Warning" not in result.stderr or
                                 len(result.stdout.split()) != 40)) or
                set(directory.iterdir()) != {probe}):
            raise ValueError(f"unexpected diagnostic for w=l={w} {result}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--ngspice", type=Path, help="also compare DC and AC with ngspice 47")
    args = parser.parse_args()
    if args.ngspice:
        args.ngspice = args.ngspice.resolve()
    with TemporaryDirectory() as tmp:
        directory = Path(tmp)
        subprocess.run([os.environ.get("CC", "cc"), HERE / "probe.c", args.archive,
                        "-lm", "-o", directory / "probe"], check=True)
        check_diagnostics(directory)
        subprocess.run([os.environ.get("CC", "cc"), HERE / "hidden.c", args.archive,
                        "-lm", "-o", directory / "hidden"], check=True)
        subprocess.run([directory / "hidden"], check=True, cwd=directory, timeout=10)
        for p in (0, 1):
            for temp in (-40, 27, 125):
                check(directory, (p, 1e-6, 180e-9, temp, -0.45 if p else 0.45,
                                  0.025 if p else 0.05), args.ngspice)
            check(directory, (p, 2e-6, 300e-9, 27, nan, nan), args.ngspice)


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.SubprocessError) as e:
        raise SystemExit(f"BSIM4 check failed: {e}")
