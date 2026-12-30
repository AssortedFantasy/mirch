"""Recover small passive circuits from measured-DC scattering data."""

import cmath
from dataclasses import dataclass
from itertools import combinations
import math


@dataclass(frozen=True)
class MotionalArm:
    r: float
    l: float
    c: float


@dataclass(frozen=True)
class Resonator:
    """Two series RLC arms in parallel with a shunt capacitance."""

    shunt_f: float
    arms: tuple[MotionalArm, ...]

    def response(self, hz, reference):
        if not hz:
            return (1.,)
        s = 1j*math.tau*hz
        y = s*self.shunt_f + sum(1/(a.r+s*a.l+1/(s*a.c)) for a in self.arms)
        return ((1-reference*y)/(1+reference*y),)

    def direct(self, reference):
        return (-1.,)

    def cards(self, pairs):
        p, n = pairs[0].split()
        yield f"Cshunt {p} {n} {self.shunt_f}"
        for i, arm in enumerate(self.arms):
            yield f"Rm{i} {p} r{i} {arm.r}"
            yield f"Lm{i} r{i} l{i} {arm.l}"
            yield f"Cm{i} l{i} {n} {arm.c}"


def _resonator(training, reference):
    from .channel import _components, _factor, _solve

    # In a narrow sweep about u=f/fmax=1 use x=(u²-1)/span. Then
    # Y*Zref/(j u) = c0 + sum w_i/(x_i - x + j u d_i). Clearing the
    # denominators gives quadratics in x plus j u times linear terms.
    top = training[-1][0]
    span = 1-(training[1][0]/top)**2
    rows = []
    for f, (r,) in training[1:]:
        u = f/top
        rows.append(((u*u-1)/span, u, (1-r)/((1+r)*1j*u)))

    def column(func):
        return _components(func(*row) for row in rows)

    cols = [column(lambda x, u, y: x**k) for k in range(3)]
    cols += [column(lambda x, u, y: 1j*u*x**k) for k in range(2)]
    cols += [column(lambda x, u, y: -y*x**k) for k in range(2)]
    cols += [column(lambda x, u, y: -1j*u*y*x**k) for k in range(2)]
    *_, b, a, d, c = _solve(_factor(cols), column(lambda x, u, y: y*x*x))

    # Factor near the positive-frequency band. Start with u=1 then
    # restore u=sqrt(1+span*x) in Newton's method for each complex root.
    center = -(a+1j*c)/2
    half = cmath.sqrt(center**2-b-1j*d)
    poles = []
    for z in (center-half, center+half):
        for _ in range(6):
            u = cmath.sqrt(1+span*z)
            derivative = 2*z+a+1j*(u*c+span*(c*z+d)/(2*u))
            z -= (z*z+a*z+b+1j*u*(c*z+d))/derivative
        u = cmath.sqrt(1+span*z)
        damping = z.imag/u.real
        poles.append((z.real+damping*u.imag, damping))

    arms = [column(lambda x, u, y: 1/(base-x+1j*u*damp)) for base, damp in poles]
    shunt, *weights = _solve(_factor(cols[:1]+arms), column(lambda x, u, y: y))
    omega = math.tau*top
    parts = []
    for w, (base, damp) in zip(weights, poles):
        inductance = reference/(omega*w*span)
        capacitance = 1/(omega**2*inductance*(1+span*base))
        parts.append(MotionalArm(reference*damp/w, inductance, capacitance))
    shunt /= omega*reference
    if (0 < shunt < math.inf and all(0 < x < math.inf for p in parts for x in (p.r, p.l, p.c))):
        return Resonator(shunt, tuple(parts))


def _cascade(phase, impedances, delays):
    # Lossless ABCD matrices normalized to the common reference.
    a, b, c, d = 1, 0, 0, 1
    for z, t in zip(impedances, delays):
        h, l = math.cos(phase*t), 1j*math.sin(phase*t)
        a, b, c, d = a*h+b*l/z, a*l*z+b*h, c*h+d*l/z, c*l*z+d*h
    transmission = 2/(a+b+c+d)
    return ((a+b-c-d)*transmission/2, transmission, transmission, (b+d-a-c)*transmission/2)


@dataclass(frozen=True)
class SteppedLine:
    ohms: tuple[float, ...]
    delays_s: tuple[float, ...]

    def response(self, hz, reference):
        return _cascade(math.tau*hz, (v/reference for v in self.ohms), self.delays_s)

    def direct(self, reference):
        a, b = ((x-reference)/(x+reference) for x in (self.ohms[0], self.ohms[-1]))
        return a, 0., 0., b

    def cards(self, pairs):
        near, far = pairs
        for i, (z, delay) in enumerate(zip(self.ohms, self.delays_s)):
            dest = far if i+1 == len(self.ohms) else f"step{i} 0"
            yield f"Tstep{i} {near} {dest} z0={z} td={delay}"
            near = dest


def _refine(rows, params):
    from .channel import _components, _dot, _factor, _solve

    k = len(params)//2

    def residual(p):
        return _components(v-m for u, data in rows
                           for v, m in zip(data, _cascade(u, p[:k], p[k:])))

    def displaced(j, delta):
        p = params.copy()
        p[j] += delta
        return residual(p)

    right = residual(params)
    for _ in range(12):
        cost = _dot(right, right)
        if cost < 1e-26*len(right):
            break
        jac = [[(a-b)/2e-6 for a, b in zip(displaced(j, -1e-6), displaced(j, 1e-6))]
               for j in range(2*k)]
        step = _solve(_factor(jac), right)
        for n in range(8):
            trial = [a+d/2**n for a, d in zip(params, step)]
            if all(0 < x < math.inf for x in trial):
                new = residual(trial)
                if _dot(new, new) < cost:
                    params, right = trial, new
                    break
        else:
            break
    return params[:k], params[k:]


def _steps(training, reference):
    from .channel import _components, _dot, _factor, _solve

    # Seed total electrical length from unwrapped transmission. For
    # small mismatches each interface contributes half the change in
    # log Z to reflection, delayed by twice the distance to that port.
    top = training[-1][0]
    length = -sum(cmath.phase(b[1]/a[1]) for (_, a), (_, b) in zip(training, training[1:]))
    gap = max(b[0]-a[0] for a, b in zip(training, training[1:]))
    if length <= 0 or gap/top*length >= math.pi:
        return
    rows = [(f/top, r) for f, r in training[1::max(1, len(training)//48)]]
    target = _components(v for _, (a, _, _, d) in rows for v in (a, d))
    count = max(3, min(32, round(2*length)))
    ends = [_components(v for u, _ in rows
                        for v in (cmath.exp(-2j*u*t), -cmath.exp(-2j*u*(length-t))))
            for t in (length*i/count for i in range(count+1))]

    def seed(indices):
        intervals = list(zip(indices, indices[1:]))
        cols = [[a-b for a, b in zip(ends[i], ends[j])] for i, j in intervals]
        weights = _solve(_factor(cols), target)
        score = sum(x*_dot(c, target) for x, c in zip(weights, cols))
        return score, weights, [length*(j-i)/count for i, j in intervals]

    for k in range(1, 4):
        try:
            _, weights, phases = max(seed((0, *cuts, count))
                                     for cuts in combinations(range(1, count), k-1))
            z, t = _refine(rows, [math.exp(2*x) for x in weights] + phases)
            line = SteppedLine(tuple(x*reference for x in z), tuple(x/(math.tau*top) for x in t))
            # The nonlinear fit can change the initial total delay.
            if (all(0 < x < math.inf for x in (*line.ohms, *line.delays_s))
                    and gap*sum(line.delays_s) < .5):
                yield line
        except (ArithmeticError, ValueError):
            continue


def identify(training, ohms, limit):
    from .channel import _response_error

    if len(training) < 11 or training[0][0] or len(set(ohms)) != 1:
        return None
    ref = ohms[0]
    try:
        if len(ohms) == 1 and training[0][1] == (1.,) and training[1][0] >= training[-1][0]/2:
            models = (_resonator(training, ref),)
        elif len(ohms) == 2 and training[0][1] == (0., 1., 1., 0.) and all(
                abs(b-c) < 1e-8 and abs(abs(a)**2+abs(c)**2-1) < 1e-8
                for _, (a, b, c, _) in training):
            models = _steps(training, ref)
        elif len(ohms) == 2 and all(max(abs(a-d), abs(b-c)) <= 1e-8
                                    for _, (a, b, c, d) in training):
            from ._channel_skin import identify as skin
            return skin(training, ref, limit)
        else:
            return None
        for model in models:
            if model is None:
                continue
            try:
                error = _response_error(training, lambda f: model.response(f, ref), min(1e-8, limit), "fit")
                return model, error
            except (ArithmeticError, ValueError):
                continue
    except (ArithmeticError, ValueError):
        pass
    return None
