"""Passive terminal equivalents for distributed RC selections.

Use a conductance-orthogonal lift and block Krylov projection. The large
operations are graph elimination, sparse charge application and skinny QR.
No dense internal-node matrix, frequency fitting or external dependencies.
"""
from dataclasses import asdict
from heapq import heapify, heappop, heappush
import math
import sys

from .spef import _Groups, _Ports, SpefError


try:
    from math import sumprod as _dot
except ImportError:  # Python 3.10 and 3.11
    def _dot(x, y):
        return math.fsum(a*b for a, b in zip(x, y, strict=True))


_EPS = sys.float_info.epsilon


def _unit(n, i):
    v = [0.0]*n
    v[i] = 1.0
    return v


def _norm(v):
    return math.sqrt(_dot(v, v))


def _mix(cols, weights):
    return [_dot(row, weights) for row in zip(*cols, strict=True)]


def _eigen(a):
    """Jacobi on a small symmetric matrix. Store eigenvectors by row."""
    n = len(a)
    u = [_unit(n, i) for i in range(n)]
    for _ in range(40):
        done = True
        for i in range(n):
            for j in range(i+1, n):
                b = a[i][j]
                if abs(b) <= 4*_EPS*math.sqrt(abs(a[i][i]))*math.sqrt(abs(a[j][j])):
                    continue
                d = (a[j][j]-a[i][i])/2
                t = b/(d+math.copysign(math.hypot(d, b), d))
                c = 1/math.hypot(1, t)
                s = t*c
                a[i][i] -= t*b
                a[j][j] += t*b
                a[i][j] = a[j][i] = 0.
                for k in range(n):
                    x, y = u[i][k], u[j][k]
                    u[i][k], u[j][k] = c*x-s*y, s*x+c*y
                    if k != i and k != j:
                        x, y = a[i][k], a[j][k]
                        a[i][k] = a[k][i] = c*x-s*y
                        a[j][k] = a[k][j] = s*x+c*y
                done = False
        if done:
            return sorted(((a[i][i], v) for i, v in enumerate(u)), reverse=True)
    raise SpefError("RC projection failed to diagonalize, use full extraction")


def _edge(graph, i, j, g):
    if not (g > 0 and math.isfinite(g)):
        raise SpefError("unrepresentable branch in RC elimination")
    total = graph[i].get(j, 0.) + g
    if not math.isfinite(total):
        raise SpefError("parallel branches exceed arithmetic range in RC elimination")
    graph[i][j] = graph[j][i] = total


def _stars(graph, ports):
    # Positive conductance star elimination. Each stored row reconstructs
    # the node from its remaining neighbors and a normalized voltage drop.
    # This avoids differencing two near-equal large via conductances.
    pending = [(len(graph[i]), i) for i in range(ports, len(graph))]
    heapify(pending)
    steps = []
    work = 0
    while pending:
        degree, i = heappop(pending)
        if not graph[i] or len(graph[i]) != degree:
            continue
        work += degree**2
        if work > 16_000_000:
            raise SpefError("excessive fill in RC projection, use a smaller selection")
        g = math.fsum(graph[i].values())
        row = [(j, v/g) for j, v in graph[i].items()]
        steps.append((i, 1/math.sqrt(g), row))
        for k, (j, w) in enumerate(row):
            del graph[j][i]
            for b, _ in row[:k]:
                _edge(graph, j, b, w*graph[i][b])
        graph[i].clear()
        for j, _ in row:
            if j >= ports:
                heappush(pending, (len(graph[j]), j))
    return steps


class _Metric:
    def __init__(self, net):
        # Retain the original ports even when a zero-ohm via joins two.
        # A zero volt constraint exposes each extra terminal explicitly.
        groups = _Groups()
        for e in net.components:
            if e.name[0] == "V":
                groups.join(e.a, e.b)
        ids = {}
        self.ports, self.static, self.caps = [], [], []
        for pin in net.pins:
            i = ids.setdefault(groups.root(pin.name), len(ids))
            node = net.nodes[pin.name]
            if i == len(self.ports):
                self.ports.append(node)
            else:
                self.static.append(("V", node, self.ports[i], 0.))
        self.p = len(ids)
        if self.p > 64:
            raise SpefError("RC reduction needs at most 64 distinct terminals, use full extraction")
        for node in net.nodes:
            ids.setdefault(groups.root(node), len(ids))
        self.n = len(ids)-self.p
        graph = [{} for _ in ids]
        plates = [{} for _ in range(len(ids)+1)]  # ground at 0 here

        for e in net.components:
            i = ids[groups.root(e.a)]
            j = ids[groups.root(e.b)] if e.b is not None else -1
            if i == j:
                continue
            if e.name[0] == "R":
                _edge(graph, i, j, 1/e.value)
            elif max(i, j) < self.p:
                self.static.append(("C", self.ports[i], self.ports[j] if j >= 0 else "0", e.value))
            else:
                _edge(plates, i+1, j+1, e.value)
                self.caps.append((i, j, math.sqrt(e.value)))

        self.steps = _stars(graph, self.p)
        if len(self.steps) != self.n:
            raise SpefError("RC projection needs resistive paths to the terminals")
        for i, p in enumerate(self.ports):
            for j, g in graph[i].items():
                if j > i:
                    self.static.append(("R", p, self.ports[j], 1/g))

        # Eliminate the capacitive graph independently. Its terminal
        # Schur complement is the instantaneous capacitive feedthrough.
        # Leave it as ordinary capacitors. A floating component needs
        # no inverse or shunt, the absolute potential cancels on edges.
        self.high = _stars(plates, self.p+1)
        pins = ["0", *self.ports]
        for i, p in enumerate(pins):
            for j, c in plates[i].items():
                if j > i:
                    self.static.append(("C", p, pins[j], c))

    def charge(self, ports, drops=None):
        """C^1/2 (Hdc - Hinf) at the ports, C^1/2 B for internal drops."""
        v = ports+[0.]*(self.n+1)  # ground at -1
        for i, scale, row in reversed(self.steps):
            v[i] = math.fsum(w*v[j] for j, w in row)
            if drops is not None:
                v[i] += scale*drops[i-self.p]
        if drops is None:
            hi = [0., *ports]+[0.]*self.n
            for i, _, row in reversed(self.high):
                hi[i] = math.fsum(w*hi[j] for j, w in row)
            for i in range(len(hi)-1):
                v[i] -= hi[i+1]
        return [c*(v[i]-v[j]) for i, j, c in self.caps]

    def adjoint(self, charge):
        """B' C^1/2' in the reverse order of charge()."""
        f = [0.]*(self.p+self.n+1)
        for (i, j, c), y in zip(self.caps, charge, strict=True):
            f[i] += c*y
            f[j] -= c*y
        for i, scale, row in self.steps:
            for j, w in row:
                f[j] += w*f[i]
            f[i] *= scale
        return f[self.p:-1]


def _extend(q, y):
    """Twice-reorthogonalized block Arnoldi, with rank deflation."""
    coeff = [0.]*len(q)
    initial = _norm(y)
    if not initial:
        return coeff
    for _ in range(2):
        for j, x in enumerate(q):
            a = _dot(x, y)
            coeff[j] += a
            if a:
                y = [u-a*v for u, v in zip(y, x)]
    length = _norm(y)
    if length > 64*_EPS*initial:
        coeff.append(length)
        q.append([v/length for v in y])
    return coeff


def _gram(cols):
    return [[_dot(a, b) for a in cols] for b in cols]


def _band(omega, terms):
    """Bound ||sum_j iw/(1+iw*tau_j) A_j||_F^2 on [0, omega].

    On each interval, add the *matrices* before taking norms of Taylor
    coefficients. Bounding each pole separately loses moment cancellation.
    A geometric tail covers the entire interval between evaluation points.
    """
    if not terms:
        return 0.
    a = max(tau for tau, _ in terms)
    if not math.isfinite(omega*a):
        raise SpefError("RC projection band exceeds arithmetic range")
    peak = 0.
    width = len(terms[0][1])
    norms = [_norm(x) for _, x in terms]
    hi = omega
    while hi:
        lo = hi/2 if hi*a > .5 else 0.
        center, half = .5j*hi+.5j*lo, .5j*(hi-lo)
        denom = [1+center*t for t, _ in terms]
        ratios = [-half*t/d for (t, _), d in zip(terms, denom)]  # |ratio| <= 1/3

        def size(weights):
            accum = [0j]*width
            for w, (_, matrix) in zip(weights, terms):
                for i, x in enumerate(matrix):
                    accum[i] += w*x
            return math.sqrt(math.fsum(abs(x)**2 for x in accum))

        bound = size([center/d for d in denom])
        factors = [half/d/d for d in denom]
        for _ in range(20):
            bound += size(factors)
            factors = [v*r for v, r in zip(factors, ratios)]
            tail = 1.5*math.fsum(abs(v)*x for v, x in zip(factors, norms))
            if tail <= .001*bound:
                break
        if not math.isfinite(bound+tail):
            raise SpefError("RC projection residual exceeds arithmetic range")
        peak = max(peak, (bound+tail)**2)
        hi = lo
    return peak


def _project(metric, z, omega, target, limit):
    # Q lives on capacitor edges. Write W = C^1/2 B, M = W W',
    # Z = C^1/2 (Hdc - Hinf). After removing Gdc and s Cinf the
    # terminal admittance is s Z' (I + s M)^-1 Z. Even when C is
    # singular, every column of Z belongs to the range of M.
    q = []
    for col in z:
        _extend(q, col)
    if not q:
        return [], 0.
    error = math.fsum(_dot(x, x) for x in z)
    w, arnoldi = [], []
    while len(w) < len(q) <= limit:
        n = len(q)
        # Process one complete block. The trailing directions span all
        # residuals of the Galerkin solve on the first n columns.
        for i in range(len(w), n):
            col = metric.adjoint(q[i])
            w.append(col)
            arnoldi.append(_extend(q, metric.charge([0.]*metric.p, col)))
        h = [[row[j] if j < len(row) else 0. for row in arnoldi]
             for j in range(n, len(q))]
        k = [[_dot(x, y) for x in q[:n]] for y in z]
        eig = _eigen(_gram(w))
        if eig[0][0] > 1024*eig[-1][0]:
            # Well-separated decay times can lose the small eigenvalues
            # to cancellation. Re-diagonalize the rotated charge vectors
            # before using any pole in either the model or its residual.
            directions = [u for _, u in eig]
            second = _eigen(_gram([_mix(w, u) for u in directions]))
            eig = [(tau, _mix(directions, u)) for tau, u in second]
        if eig[-1][0] <= 0:
            raise SpefError("ill-conditioned projected capacitance, use full extraction")
        # R = Z - (I+sM) Q (I+sT)^-1 Q'Z. On the imaginary axis the
        # inverse has norm <= 1. Galerkin orthogonality makes the error
        # exactly s R' (I+sM)^-1 R in exact arithmetic (no conjugate).
        terms = []
        if h:
            for tau, u in eig:
                row = [_dot(x, u) for x in k]
                terms.append((tau, [_dot(b, u)*v for b in h for v in row]))
        error = _band(omega, terms)
        if error <= target:
            return [(t, [_dot(u, x) for x in k]) for t, u in eig], error

    raise SpefError(f"order limit {limit} insufficient for RC reduction, "
                    f"last band bound {error:.5g} F at order {len(w)}. "
                    "Increase max_order or use full extraction")


def _modes(metric, omega, error_f, max_order):
    z = [metric.charge(_unit(metric.p, i)) for i in range(metric.p)]
    total = math.fsum(c*c for _, _, c in metric.caps)
    guard = 256*_EPS*(1+metric.n+len(metric.caps))*total
    if guard > error_f:
        raise SpefError(f"requested RC reduction error below arithmetic allowance {guard:.5g} F")
    energy = math.fsum(_dot(x, x) for x in z)
    # Equal RC products can balance a bridge to machine precision.
    # No arm is necessary when the entire omitted response fits in
    # roundoff. The resolvent has norm <= 1 at all real frequencies.
    if energy <= min(error_f-guard, (64*_EPS)**2*total):
        modes, error = [], energy
    else:
        modes, error = _project(metric, z, omega, error_f-guard, max_order)
    # Check the full capacitance moment of the synthesized positive arms.
    discrepancy = []
    for i, a in enumerate(z):
        for j, b in enumerate(z):
            delta = _dot(a, b)-math.fsum(x[i]*x[j] for _, x in modes)
            discrepancy.append(delta)
    if not math.isfinite(error+guard) or not _norm(discrepancy) <= guard:
        raise SpefError("RC projection lost terminal capacitance, use full extraction")
    return modes, dict(order=len(modes), truncation_bound_f=error,
                       arithmetic_allowance_f=guard, moment_error_f=_norm(discrepancy))


def _arm(k, ports, tau, gain):
    # Each arm sees a'v, and returns a i. E and F together form an ideal
    # transformer and exchange zero net power. Keep the dissipating resistor
    # explicit so its Johnson current also reaches the original terminals.
    scale = max(map(abs, gain))
    if not scale:
        return
    c = scale*scale
    taps = [(pin, a/scale) for pin, a in zip(ports, gain) if a]
    branch = f"./cap{k}"
    if len(taps) == 1:
        p, n = taps[0][0], "0"
    elif len(taps) == 2 and taps[0][1] == -taps[1][1]:
        p, n = taps[0][0], taps[1][0]
    else:
        for j, (pin, a) in enumerate(taps):
            dest = f"./e{k}_{j+1}" if j+1 < len(taps) else "0"
            yield f"E{k}_{j} ./e{k}_{j} {dest} {pin} 0 {a!r}"
            yield f"F{k}_{j} {pin} 0 Vs{k} {a!r}"
        p, n = f"./arm{k}", "0"
        yield f"Vs{k} ./e{k}_0 {p} 0"
    if not (0 < c < math.inf and 0 < tau/c < math.inf):
        raise SpefError("unrepresentable RC mode, use full extraction")
    yield f"Rm{k} {p} {branch} {tau/c!r}"
    yield f"Cm{k} {branch} {n} {c!r}"


class ReducedNetwork(_Ports):
    """Pin-compatible passive RC approximation. Internal probes stay on the full model."""
    def __init__(self, net, band_hz, error_f, max_order):
        for key, value in [("band_hz", band_hz), ("error_f", error_f)]:
            if (isinstance(value, bool) or not isinstance(value, (int, float))
                    or not 0 < value < math.inf):
                raise SpefError(f"RC reduction needs positive finite {key}")
        if type(max_order) is not int or not 1 <= max_order <= 64:
            raise SpefError("RC reduction needs 1 <= max_order <= 64")
        self.nets, self.pins, self._by_net = net.nets, net.pins, net._by_net
        self._divider, self._delimiter = net._divider, net._delimiter
        self.grounded, self.outside, self.boundary = net.grounded, net.outside, net.boundary
        self.nodes = {p.name: net.nodes[p.name] for p in net.pins}
        try:
            omega = 2*math.pi*band_hz
            if not math.isfinite(omega):
                raise SpefError("RC projection band exceeds arithmetic range")
            metric = _Metric(net)
            modes, info = _modes(metric, omega, error_f, max_order)
            if any(not 0 < x < math.inf for kind, _, _, x in metric.static if kind != "V"):
                raise SpefError("unrepresentable terminal branch, use full extraction")
            active = {node for _, a, b, _ in metric.static for node in (a, b)}
            active.update(p for _, gain in modes for p, a in zip(metric.ports, gain) if a)
            self._connected = {name for name, local in self.nodes.items() if local in active}
            cards = [f"{kind}k{k} {p} {n} {value!r}"
                     for k, (kind, p, n, value) in enumerate(metric.static)]
            for k, (tau, gain) in enumerate(modes):
                cards.extend(_arm(k, metric.ports, tau, gain))
        except ArithmeticError as exc:
            raise SpefError("RC reduction arithmetic out of range, use full extraction") from exc
        if not cards:
            raise SpefError("no terminal response, use full extraction")
        self._deck = cards
        self.report = dict(info, band_hz=band_hz, requested_error_f=error_f, max_order=max_order,
                           elements=len(cards), source=net.summary())

    def manifest(self):
        return dict(reduction=self.report, nets=self.nets, pins=[asdict(p) for p in self.pins],
                    nodes=self.nodes, grounded=self.grounded, outside=self.outside)

    def _endpoints(self):
        return self._connected

    def _cards(self):
        info = self.report
        yield f"* Passive SPEF approximation, order {info['order']}, DC to {info['band_hz']} Hz"
        yield f"* Projection truncation bound ||delta Y||/omega <= {info['truncation_bound_f']!r} F"
        yield "* Exact arithmetic. Excludes rounding of static branches and time integration."
        yield from self._deck
