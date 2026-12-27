"""Check DC common modes against small, exact passive nodal systems."""

from fractions import Fraction
import argparse
import json
import math
import random
import subprocess


def networks():
    # The same 1 TOhm return, split on either side of an extra tap.
    for arm in ("Rb b 0 1e12", "Rb b u 4e11\nRc u 0 6e11",
                "Rb b u 6e11\nRc u 0 4e11", "Rb b u 5e11\nRc u v 2e11\nRd v 0 3e11",
                "Rb b u 2e11\nRc u v 3e11\nRd v 0 5e11"):
        for shunt in (".001", ".01", "1", "100"):
            for drive in ("I1 b a 1", "I1 0 a 1\nI2 b 0 1", "I1 b a 1\nI2 0 a 1e-13"):
                yield f"{drive}\nR0 a b {shunt}\nRa a 0 1e12\n{arm}\n"

    # A bridge that is stronger than either return can still leave two
    # weakly determined voltages. One common mode is insufficient.
    for power in range(10, 16):
        for terminals in ("a c", "a d", "b c", "b d"):
            yield f"""I1 b a 1
I2 d c .5
R0 a b .001
R1 c d .05
R2 a 0 1e12
R3 b 0 5e12
R4 c 0 1e12
R5 d 0 1e13
R6 {terminals} 1e{power}
"""


def islands(seed):
    """Randomly oriented drives and leakage links between 2–5 shunts."""
    rng = random.Random(seed)
    for index in range(100):
        cards = []
        for i in range(rng.randrange(2, 6)):
            cards += [
                f"R{i} a{i} b{i} 1e{rng.randint(-4, 1)}",
                f"Rr{i} a{i} 0 {rng.randint(1, 4)}e{rng.randint(10, 14)}",
                f"Rd{i} b{i} 0 {rng.randint(1, 4)}e{rng.randint(10, 14)}",
                f"I{i} a{i} b{i} {rng.randint(-4, 4)}e{rng.randint(-2, 0)}",
            ]
            if i:
                cards.append(f"Rb{i} b{i} a{rng.randrange(i)} {rng.randint(1, 4)}e{rng.randint(10, 14)}")
        if index % 2:
            cards.append("Iref 0 a0 1e-13")
        rng.shuffle(cards)
        yield "\n".join(cards) + "\n"


def oracle(deck):
    """Exact conductances and currents from the decimal input strings."""
    cards = [line.split() for line in deck.splitlines()]
    nodes = sorted({n for row in cards for n in row[1:3]} - {"0"})
    n = len(nodes)
    matrix = [[Fraction(0)] * (n+1) for _ in nodes]
    for name, p, q, value in cards:
        for a, b, sign in ((p, q, -1), (q, p, 1)):
            if a == "0":
                continue
            i = nodes.index(a)
            if name.startswith("I"):
                matrix[i][-1] += sign*Fraction(value)
            elif name.startswith("R"):
                g = 1/Fraction(value)
                matrix[i][i] += g
                if b != "0":
                    matrix[i][nodes.index(b)] -= g
            else:
                raise ValueError(name)
    # Grounded positive conductances give positive leading minors.
    for i in range(n):
        pivot = matrix[i][i]
        matrix[i] = [v/pivot for v in matrix[i]]
        for j in range(n):
            if j != i:
                g = matrix[j][i]
                matrix[j] = [v-g*w for v, w in zip(matrix[j], matrix[i])]
    return dict(zip(nodes, (float(row[-1]) for row in matrix)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mirch")
    parser.add_argument("--seed", type=int, help="Draw 100 linked networks in place of the 84 fixed cases")
    args = parser.parse_args()
    failed = 0
    cases = networks() if args.seed is None else islands(args.seed)
    for number, network in enumerate(cases, 1):
        expected = oracle(network)
        deck = network + ".op\n" + "".join(f".measure m{k} v({k})\n" for k in expected)
        proc = subprocess.run([args.mirch, "--generic", "-"], input=deck, text=True,
                              capture_output=True, timeout=5)
        if proc.returncode:
            problem = proc.stderr or proc.stdout
        else:
            problem = ""
            result = json.loads(proc.stdout)["results"]
            for k, wanted in expected.items():
                item = result[f"m{k}"]
                if (item["unit"] != "V" or item["status"] != "ok" or
                        not math.isclose(item["value"], wanted, rel_tol=1e-10, abs_tol=1e-13)):
                    problem = f"v({k}) expected {wanted:.17g} V, got {item}"
                    break
        if problem:
            if not failed:
                print(f"First failure on case {number}\n{deck}{problem}")
            failed += 1
    print(f"{number-failed}/{number} networks passed")
    return int(failed > 0)


if __name__ == "__main__":
    raise SystemExit(main())
