"""Recover a repeated multi-conductor RLGC section without assuming fixed modes."""

from dataclasses import dataclass
import math
from statistics import median

from ._channel_passivity import _positive


def _identity(n):
    return [[float(i == j) for j in range(n)] for i in range(n)]


def _solve(a, b):
    # Small complex systems (at most eight ports), with partial pivoting.
    n = len(a)
    rows = [x+y for x, y in zip(a, b)]
    for i in range(n):
        k = max(range(i, n), key=lambda j: abs(rows[j][i]))
        rows[i], rows[k] = rows[k], rows[i]
        pivot = rows[i][i]
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(n):
            if j != i:
                rows[j] = [x-rows[j][i]*y for x, y in zip(rows[j], rows[i])]
    return [row[n:] for row in rows]


def _add_product(a, b, c):
    columns = list(zip(*c))
    return [[x+sum(u*v for u, v in zip(row, col)) for x, col in zip(base, columns)]
            for base, row in zip(a, b)]


@dataclass(frozen=True)
class Bus:
    """Per-trace series RL, shunt GC and symmetric pair couplings in lane order."""

    r: tuple[float, ...]
    l: tuple[float, ...]
    g: tuple[float, ...]
    c: tuple[float, ...]
    k: tuple[tuple[float, ...], ...]
    cm: tuple[tuple[float, ...], ...]
    last_shunt: float

    def response(self, hz, reference, count, ends):
        # At the far end write voltage and forward current in terms of
        # incoming and outgoing waves. Walk back to the near end by KCL
        # and KVL. This keeps the order of all matrix products intact.
        m = len(self.r)
        s = 1j*math.tau*hz
        z, y = [], []
        for i in range(m):
            z.append([s*x*(math.sqrt(self.l[i])*math.sqrt(self.l[j]))/reference
                      for j, x in enumerate(self.k[i])])
            y.append([-s*x*reference for x in self.cm[i]])
            z[i][i] = (self.r[i]+s*self.l[i])/reference
            y[i][i] = (self.g[i]+s*(self.c[i]+sum(self.cm[i])))*reference
        eye = _identity(m)
        v = [row+row for row in eye]
        u = [[-x for x in row]+row for row in eye]
        for j in range(count):
            shunt = y if j else [[self.last_shunt*x for x in row] for row in y]
            u = _add_product(u, shunt, v)
            v = _add_product(v, z, u)
        # v = a_near + b_near, u = a_near - b_near. Collect all
        # outgoing waves on the left and all incident waves on the right.
        lhs, rhs = [], []
        for sign, rows in ((1, v), (-1, u)):
            for col, row in zip(eye, rows):
                lhs.append([sign*x for x in col]+[-x for x in row[m:]])
                rhs.append([-x for x in col]+row[:m])
        result = [0j]*(4*m*m)
        order = ends[0]+ends[1]
        for i, row in zip(order, _solve(lhs, rhs)):
            for j, x in zip(order, row):
                result[(i-1)*2*m+(j-1)] = x
        return result

    def cards(self, pairs, count, ends):
        # Unit-ratio ideal transformers preserve differential pin pairs.
        for end, ports in enumerate(ends):
            for i, port in enumerate(ports):
                key = f"{end}_{i}"
                pair = pairs[port-1]
                yield f"E{key} e{key} 0 {pair} 1"
                yield f"F{key} {pair} V{key} 1"
                yield f"V{key} e{key} v{key} 0"
        lanes = range(len(self.r))
        nodes = [f"v0_{i}" for i in lanes]
        for p in range(count):
            last = p+1 == count
            weight = self.last_shunt if last else 1.
            dest = [f"v1_{i}" if last else f"x{p}_{i}" for i in lanes]
            for i in lanes:
                key = f"{p}_{i}"
                node = nodes[i]
                if self.r[i]:
                    yield f"R{key} {node} r{key} {self.r[i]}"
                    node = f"r{key}"
                yield f"L{key} {node} {dest[i]} {self.l[i]}"
                yield f"C{key} {dest[i]} 0 {self.c[i]*weight}"
                if self.g[i]:
                    yield f"Rg{key} {dest[i]} 0 {1/(self.g[i]*weight)}"
                for j in range(i):
                    if self.k[i][j]:
                        yield f"K{key}_{j} L{key} L{p}_{j} {self.k[i][j]}"
                    if self.cm[i][j]:
                        yield f"Cm{key}_{j} {dest[i]} {dest[j]} {self.cm[i][j]*weight}"
            nodes = dest


def _admittance(data, n):
    eye = _identity(n)
    plus = [[x+data[i*n+j] for j, x in enumerate(row)] for i, row in enumerate(eye)]
    minus = [[x-data[i*n+j] for j, x in enumerate(row)] for i, row in enumerate(eye)]
    return _solve(plus, minus)


def _ends(data, y):
    # Require a dominant through path between the ends of each lane at
    # the first training frequency. Only the far end adds shunt charge.
    n = len(y)
    mate = [max((j for j in range(n) if j != i), key=lambda j: abs(data[i*n+j]))
            for i in range(n)]
    if any(mate[j] != i for i, j in enumerate(mate)):
        raise ValueError("No mutual through paths")
    left = tuple(i for i, j in enumerate(mate) if y[i][i].imag < y[j][j].imag)
    if len(left)*2 != n:
        raise ValueError("Unresolved end assignment")
    return left, tuple(mate[i] for i in left)


def _positive_energy(k):
    # L = diag(sqrt(Li)) (I+K) diag(sqrt(Li)). Pairwise bounds on
    # K do not suffice. Test I+K with a small diagonal margin, using
    # exact integer Sylvester elimination on the stored dyadic values.
    entries = [(1.-2**-40 if i == j else x).as_integer_ratio()
               for i, row in enumerate(k) for j, x in enumerate(row)]
    scale = max(d for _, d in entries)
    return _positive([n*(scale//d) for n, d in entries], len(k))


def _section(rows, near, far, fraction, reference):
    # Removing the final shunt makes the remaining stack symmetric.
    # Recover its full value and restore any missing half before using
    # the analogous series identity in open-circuit impedances.
    m = len(near)
    values = []
    for f, measured in rows:
        y = [[(measured[i][j]-measured[u][v])/fraction for j, v in zip(far, near)]
             for i, u in zip(far, near)]
        full = [row[:] for row in measured]
        for i, row in zip(far, y):
            for j, x in zip(far, row):
                full[i][j] += (1-fraction)*x
        inv = _solve(full, _identity(2*m))
        z = [[inv[u][v]-inv[i][j] for j, v in zip(far, near)] for i, u in zip(far, near)]
        values.append((math.tau*f, z, y))

    # Medians limit cancellation near singular open/short conversions.
    # Discard tiny spurious links, then check every original S entry.
    def loss(column):
        x = median(column)
        return x if x > 1e-12 else 0.

    lanes = range(m)
    r = tuple(loss(z[i][i].real for _, z, _ in values)*reference for i in lanes)
    g = tuple(loss(y[i][i].real for _, _, y in values)/reference for i in lanes)
    l = tuple(median(z[i][i].imag/w for w, z, _ in values)*reference for i in lanes)
    cap = tuple(median(y[i][i].imag/w for w, _, y in values)/reference for i in lanes)
    if not all(0 < x < math.inf for x in (*l, *cap)):
        raise ValueError("Nonpositive storage")
    k = [[0.]*m for _ in lanes]
    cm = [[0.]*m for _ in lanes]
    for i in lanes:
        for j in range(i):
            mutual = median(z[i][j].imag/w for w, z, _ in values)*reference
            coupling = mutual/(math.sqrt(l[i])*math.sqrt(l[j]))
            if abs(coupling) > 1e-12:
                k[i][j] = k[j][i] = coupling
            link = -median(y[i][j].imag/w for w, _, y in values)/reference
            if link > 1e-12*min(cap[i], cap[j]):
                cm[i][j] = cm[j][i] = link
    c = tuple(x-sum(row) for x, row in zip(cap, cm))
    if not (_positive_energy(k) and
            all(0 < x*fraction < math.inf for x in c) and
            all(not x or x*fraction > 0 for row in cm for x in row) and
            all(math.isfinite(x) for x in r) and
            all(not x or 0 < 1/(fraction*x) < math.inf for x in g)):
        raise ValueError("No passive coupled section")
    return Bus(r, l, g, c, tuple(map(tuple, k)), tuple(map(tuple, cm)), fraction)


def candidates(training, ohms):
    n = len(ohms)
    try:
        rows = [(f, _admittance(data, n)) for f, data in training]
        near, far = _ends(training[0][1], rows[0][1])
    except (ArithmeticError, ValueError):
        return
    pins = tuple(tuple(i+1 for i in group) for group in (near, far))
    for fraction in (1., .5):
        try:
            yield pins, _section(rows, near, far, fraction, ohms[0])
        except (ArithmeticError, ValueError):
            continue
