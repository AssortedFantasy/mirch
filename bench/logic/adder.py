"""Generate transistor-level NAND ripple adders and Wallace trees. Times inside Python are ps."""
from dataclasses import dataclass
from itertools import pairwise
import argparse
import random

VDD = 1.8
SLEW = 100
FIRST = 500
MODELS = (".model nm nmos (level=1 vto=.45 kp=200u lambda=.04)",
          ".model pm pmos (level=1 vto=-.5 kp=100u lambda=.025)")


def stimulus(n, pattern, repeats=1):
    high, mask = 1 << (n-1), (1 << n) - 1
    if pattern in ("dense", "skew"):
        sequence = [(0, 0), (mask, mask)] * 2 + [(0, 0)]
    elif pattern == "shuffle":
        pairs = [(0, 0)]
        gen = random.Random(19027)
        for _ in range(2):
            for bit in gen.sample(range(2*n), 2*n):
                a, b = pairs[-1]
                if bit < n:
                    a ^= 1 << bit
                else:
                    b ^= 1 << (bit - n)
                pairs.append((a, b))
        sequence = pairs
    else:
        fixed = mask if pattern in ("carry", "swap") else 0
        sequence = [(fixed, b) for b in (0, 1, 1+high, high, 0)]
        if pattern in ("swap", "swapquiet"):
            sequence = [(b, a) for a, b in sequence]
    return [sequence[0]] + sequence[1:]*repeats


@dataclass(frozen=True)
class Gate:
    y: str
    a: str
    b: str


def gates(n):
    cells = []
    for i in range(n):
        a, b, p = f"a{i}", f"b{i}", f"p{i}"
        u, v = f"u{i}", f"v{i}"
        x = f"x{i}" if i else "s0"
        cells.extend([Gate(p, a, b), Gate(u, a, p), Gate(v, b, p), Gate(x, u, v)])
        carry = f"c{i}"
        if not i:
            cells.append(Gate(carry, p, p))
            continue
        prev, q, r, t = f"c{i-1}", f"q{i}", f"r{i}", f"t{i}"
        cells.extend([Gate(q, x, prev), Gate(r, x, q), Gate(t, prev, q),
                      Gate(f"s{i}", r, t), Gate(carry, p, q)])
    return cells


def wallace(n):
    """Compress triples within each column in parallel, then ripple the last two rows."""
    cells = []

    def nand(a, b):
        wire = f"g{len(cells)}"
        cells.append(Gate(wire, a, b))
        return wire

    def add(a, b, carry=None):
        ab = nand(a, b)
        prop = nand(nand(a, ab), nand(b, ab))
        if carry is None:
            return prop, nand(ab, ab)
        saved = nand(prop, carry)
        return nand(nand(prop, saved), nand(carry, saved)), nand(ab, saved)

    columns = [[] for _ in range(2*n)]
    for i in range(n):
        for j in range(n):
            low = nand(f"a{i}", f"b{j}")
            columns[i+j].append(nand(low, low))
    while max(map(len, columns)) > 2:
        reduced = [[] for _ in columns]
        for i, col in enumerate(columns):
            while len(col) >= 3:
                total, carry = add(*col[:3])
                reduced[i].append(total)
                reduced[i+1].append(carry)
                col = col[3:]
            reduced[i].extend(col)
        columns = reduced

    rename = {}
    for i, col in enumerate(columns):
        if len(col) == 1:
            bit = col[0]
        else:
            bit, carry = add(*col)
            columns[i+1].append(carry)
        rename[bit] = f"p{i}"
    return [Gate(rename.get(g.y, g.y), g.a, g.b) for g in cells]


def product(n, a, b):
    return {f"p{i}": ((a*b) >> i) & 1 for i in range(2*n)}


def initial(cells, n, values):
    state = {f"{port}{i}": (num >> i) & 1
             for port, num in zip("ab", values) for i in range(n)}
    for gate in cells:
        a, b = state[gate.a], state[gate.b]
        state[gate.y] = 1 - (a & b)
        # Specify the floating midpoint charge explicitly when both devices
        # are off. With only the upper gate high, precharge it to the output.
        state["m"+gate.y] = a & (1-b)
    return state


def arithmetic(n, a, b):
    expected = {f"s{i}": ((a+b) >> i) & 1 for i in range(n)}
    for i in range(n):
        mask = (2 << i) - 1
        expected[f"c{i}"] = ((a & mask) + (b & mask)) >> (i+1)
    return expected


def verify():
    exhaustive(gates(4), arithmetic)
    exhaustive(wallace(4), product)


def exhaustive(cells, expected):
    for a in range(16):
        for b in range(16):
            nodes = initial(cells, 4, (a, b))
            for key, bit in expected(4, a, b).items():
                if nodes[key] != bit:
                    raise AssertionError(f"{key} disagrees for A={a} B={b}")


@dataclass(frozen=True)
class Case:
    bits: int
    pattern: str
    repeats: int = 1
    coupled: bool = False
    multiply: bool = False

    def expected(self, values):
        return (product if self.multiply else arithmetic)(self.bits, *values)

    @property
    def skew(self):
        return 60 if self.pattern == "skew" else 0

    @property
    def windows(self):
        return stimulus(self.bits, self.pattern, self.repeats)

    @property
    def span(self):
        return 1800 + self.bits * 180 if self.multiply else 1200 + self.bits * 100

    @property
    def stop(self):
        return FIRST + (len(self.windows) - 1) * self.span

    @property
    def pins(self):
        return tuple(self.expected((0, 0)))

    def transitions(self):
        for j, (prev, nxt) in enumerate(pairwise(self.windows)):
            launch = FIRST + self.span * j
            yield j, launch, launch+self.span, self.expected(prev), self.expected(nxt)

    def core(self):
        cells = (wallace if self.multiply else gates)(self.bits)
        state = initial(cells, self.bits, self.windows[0])
        lines = ["Vdd vdd 0 1.8", *MODELS]
        for k, name in enumerate("ab"):
            for i in range(self.bits):
                pin = f"{name}{i}"
                values = [(ab[k] >> i) & 1 for ab in self.windows]
                pwl = [f"0 {VDD*values[0]:g}"]
                for j, (old, new) in enumerate(pairwise(values)):
                    if old != new:
                        t = FIRST + self.span * j + k*self.skew
                        pwl.append(f"{t}p {VDD*old:g} {t+SLEW}p {VDD*new:g}")
                drive = f"pwl({' '.join(pwl)})" if len(pwl)>1 else f"{VDD*values[0]:g}"
                lines.append(f"V{pin} {pin} 0 {drive}")
        for g in cells:
            y, m = g.y, "m"+g.y
            lines.extend([f"M{y}p0 {y} {g.a} vdd vdd pm w=1.7u l=180n",
                          f"M{y}p1 {y} {g.b} vdd vdd pm w=1.7u l=180n",
                          f"M{y}n0 {y} {g.a} {m} 0 nm w=2u l=180n",
                          f"M{y}n1 {m} {g.b} 0 0 nm w=2u l=180n",
                          f"C{y} {y} 0 10f ic={VDD*state[y]:g}",
                          f"C{m} {m} 0 5f ic={VDD*state[m]:g}"])
        if self.coupled:
            for i in range(self.bits):
                a, b = f"s{i}", f"c{i}"
                lines.append(f"Ccouple{i} {a} {b} 0.2f ic={VDD*(state[a]-state[b]):g}")
        return lines

    def queries(self, ranks=None):
        """Yield name, probe, metric, arguments and unit for every timed request."""
        if self.multiply and self.pattern in ("dense", "skew", "shuffle") and ranks is None:
            raise ValueError("reconvergent products require a refined crossing schedule")
        ranks = ranks or {}
        for j, t, end, prev, nxt in self.transitions():
            window = f"from={t}p to={end}p"
            yield f"q{j}", "i(Vdd)", "integral", window, "C"
            for pin in self.pins:
                base = f"{pin}w{j}"
                probe = f"v({pin})"
                yield base+"rail", probe, "find", f"at={end}p", "V"
                if prev[pin] == nxt[pin]:
                    metric = "min" if prev[pin] else "max"
                    yield base+"glitch", probe, metric, window, "V"
                else:
                    direction = "rise" if nxt[pin] else "fall"
                    for mark, level in [(20,.36), (50,.9), (80,1.44)]:
                        name = f"{base}t{mark}"
                        # The 60 ps adder skew creates a double arrival at s1.
                        # Multiplier ranks vary by product, launch and level.
                        skewed = self.skew and pin == "s1" and j % 2 == 0 and mark > 20
                        rank = ranks.get(name, 2 if skewed else 1)
                        args = f"{direction}={rank} level={level} {window}"
                        yield name, probe, "when", args, "s"

    def example(self, step=10, rtol=.001, atol=1e-5, ranks=None):
        lines = self.core()
        lines.append(f".tran to={self.stop}p init=given maxstep={step}p rtol={rtol} atol={atol}")
        for name, probe, metric, args, _ in self.queries(ranks):
            op = "" if metric in ("when", "find") else metric+" "
            lines.append(f".measure {name} {probe} {op}{args}")
        return "\n".join([*lines, ".end", ""])


def case_id(name):
    parts = name.split("-")
    if len(parts) < 2:
        raise ValueError(f"invalid case {name}")
    multiply = parts[0].startswith("mul")
    n, mode = int(parts[0].removeprefix("mul")), parts[1]
    if n not in (2,4,8,16) or mode not in ("carry","quiet","swap","swapquiet","dense","skew","shuffle"):
        raise ValueError(f"invalid case {name}")
    couple, repeat = False, 1
    for extra in parts[2:]:
        if extra == "coupled":
            couple = True
        elif extra.startswith("x") and extra[1:].isdigit() and int(extra[1:]) >= 1:
            repeat = int(extra[1:])
        else:
            raise ValueError(f"invalid case option {extra}")
    if multiply and couple:
        raise ValueError("interconnect coupling is only available on adder cases")
    return Case(n, mode, repeat, couple, multiply)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bits", type=int, choices=(2,4,8,16))
    p.add_argument("pattern", choices=("carry","quiet","swap","swapquiet","dense","skew","shuffle"))
    p.add_argument("--repeats", type=int, default=1)
    p.add_argument("--coupled", action="store_true")
    p.add_argument("--multiply", action="store_true")
    args = p.parse_args()
    if args.multiply and args.coupled:
        p.error("--coupled is only available on adder cases")
    if args.repeats < 1:
        p.error("repeats must be positive")
    verify()
    case = Case(**vars(args))
    ranks = None
    if case.multiply and case.pattern in ("dense", "skew", "shuffle"):
        import tempfile
        from pathlib import Path
        from oracle import compile_reference, reference
        with tempfile.TemporaryDirectory() as tmp:
            binary = Path(tmp)/"reference"
            compile_reference(binary)
            ranks = reference(binary, case)["ranks"]
    print(case.example(ranks=ranks), end="")
