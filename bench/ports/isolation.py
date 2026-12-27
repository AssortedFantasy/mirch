"""Does naming a different datum change the sign of a tiny transfer?"""

import argparse
from fractions import Fraction
from pathlib import Path
import shlex
import sys
import tempfile

from check import Trial, check, mirch
from mesh import reference


def exact(branches):
    return [(p, q, Fraction(r)) for p, q, r in branches]


def circuits():
    # Two low impedance contacts and a shunt share terminal 1. The weak
    # receiver spans nodes 0 and 2. Probe it from ports 1 and 4.
    for z, leak, load, shunt in ((1e-4, 1e12, 1e9, 1e-9), (1e-12, 1e18, 1e5, 1e-12),
                                 (.01, 1e15, 1e11, .001), (1e-8, 1e12, 1e11, 1e-12)):
        parts = exact([(2, 3, leak), (3, 4, 1e15), (0, 1, load)])
        ports = exact([(1, 3, z), (0, 2, load), (1, 2, shunt), (1, 4, z)])
        yield parts, ports, ((1, 0), (0, 1), (1, 3), (3, 1))
    # No single busiest return. Two alternate grounds still failed on this mesh.
    parts = exact([(1, 2, 1e15), (2, 3, 1e-12), (3, 4, 1e-9), (2, 4, 1e9)])
    ports = exact([(0, 1, 1e15), (2, 4, 1e-9), (0, 3, 10), (1, 4, 1e-9), (2, 3, 1e-9)])
    yield parts, ports, ((3, 4), (4, 3))


def cases():
    for parts, ports, pairs in circuits():
        # Independently eliminate the original rational circuit just once.
        expected = reference(parts, ports)
        # A node used only by ports must stay at ground to be named.
        pins = {pin for p, q, _ in parts for pin in (p, q)}
        for ground in (range(5) if 0 in pins else [0]):
            labels = list(range(5))
            labels[ground], labels[0] = 0, ground
            net = "".join(f"R{i} {labels[p]} {labels[q]} {float(r)}\n"
                          for i, (p, q, r) in enumerate(parts))
            specs = tuple(f"{labels[p]},{labels[q]},{float(r)}" for p, q, r in ports)
            yield ground, pairs, net + ".ac freq=1Meg\n", Trial("isolation", "", specs, (1_000_000,), [expected])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mirch", type=Path, default=Path("out/mirch"))
    parser.add_argument("--show", action="store_true")
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        cwd = Path(tmp)
        path = cwd/"contacts.cir"
        for ground, pairs, net, trial in cases():
            path.write_text(net)
            try:
                points = list(mirch(args.mirch.resolve(), trial, cwd, deck=path))
                check(trial, points)
                s = points[0][1]
                for i, j in pairs:
                    expected = trial.expected[0][i][j]
                    if abs(s[i][j] / expected - 1) > 2e-8:
                        raise ValueError(f"S{i+1}{j+1} expected {expected}, got {s[i][j]}")
                if args.show:
                    print(f"ground {ground}", *(f"S{i+1}{j+1} {s[i][j].real:.15g}"
                                              for i, j in pairs[::2]))
            except ValueError as exc:
                print(exc, net, *("--port "+p for p in trial.ports), sep="\n", file=sys.stderr)
                print("Replay", shlex.join(sys.orig_argv), file=sys.stderr)
                return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
