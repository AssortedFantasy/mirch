"""Split a uniform square-root skin-effect line into passive cells."""

from dataclasses import dataclass
import math

from ._channel_ladder import Skin


@dataclass(frozen=True)
class SkinLine:
    """Total flight time, per-cell losses and inferred whole-line leakage."""

    ohms: float
    flight_s: float
    sections: int
    series_ohms: float
    shunt_siemens: float
    branches: tuple[Skin, ...]
    dc_g_siemens: float
    band_g_siemens: float

    def direct(self, reference):
        rho = (self.ohms-reference)/(self.ohms+reference)
        return rho, 0., 0., rho

    def response(self, hz, reference):
        # One symmetric cell. At DC the parallel RL terms vanish and
        # the static pi has the exact uniform-line matrix exponential.
        s = 1j*math.tau*hz
        loss = sum(x.r*(s*x.tau)/(1+s*x.tau) for x in self.branches)
        b = (self.series_ohms+loss)/reference
        g = self.shunt_siemens*reference
        a, c = 1+b*g, g*(2+b*g)
        # Surround the loss with two half flights. Square to full length.
        phase = math.pi*hz*self.flight_s/self.sections
        h, j = math.cos(phase), 1j*math.sin(phase)
        u, v = j*(self.ohms/reference), j*(reference/self.ohms)
        a, b, c = ((h*h+u*v)*a+h*(u*c+v*b),
                   2*h*u*a+h*h*b+u*u*c, 2*h*v*a+v*v*b+h*h*c)
        for _ in range(self.sections.bit_length()-1):
            a, b, c = a*a+b*c, 2*a*b, 2*a*c
        t = 2/(2*a+b+c)
        r = (b-c)*t/2
        return r, t, t, r

    def cards(self, pairs):
        yield f"* Skin-effect line, {self.sections} split cells, flight {self.flight_s} s"
        yield (f"* Whole-line leakage uses DC {self.dc_g_siemens} S, "
               f"positive-frequency estimate {self.band_g_siemens} S")
        t = self.flight_s/self.sections
        near, far = pairs
        for i in range(self.sections):
            node = f"a{i}"
            yield f"Tskin{i} {near} {node} 0 z0={self.ohms} td={t if i else t/2}"
            if self.shunt_siemens:
                yield f"Ra{i} {node} 0 {1/self.shunt_siemens}"
            if self.series_ohms:
                yield f"Rdc{i} {node} r{i} {self.series_ohms}"
                node = f"r{i}"
            for k, branch in enumerate(self.branches):
                dest = f"b{i}_{k}"
                yield f"R{dest} {node} {dest} {branch.r}"
                yield f"L{dest} {node} {dest} {branch.r*branch.tau}"
                node = dest
            if self.shunt_siemens:
                yield f"Rend{i} {node} 0 {1/self.shunt_siemens}"
            near = f"{node} 0"
        yield f"Tend {near} {far} z0={self.ohms} td={t/2}"


def _branches(low, high, amplitude):
    from .channel import _components, _factor, _solve

    # Relative-error fit to (1+j)*sqrt(f/fmax) on a logarithmic grid.
    # Require positive Foster residues, including after unit conversion.
    ratio = low/high
    grid = [(ratio/2)**(i/64) for i in range(65)]
    n = 8
    poles = [ratio/10*(100/ratio)**(i/(n-1)) for i in range(n)]
    cols = [_components(1j*math.sqrt(q)/(p+1j*q) for q in grid) for p in poles]
    weights = _solve(_factor(cols), _components(1+1j for _ in grid))
    if not all(w > 0 for w in weights):
        # On short spans the least-squares residues can change sign.
        # For z = j*f/fmax, sqrt(2z) = (2*sqrt(2)/pi) ∫ z/(z+t²) dt
        # from zero to infinity. Set t = a*tan(theta) and take positive
        # midpoint weights. Center a² on the same log interval as the fit.
        a = (ratio/2)**.25
        angles = [math.pi*(i+.5)/(2*n) for i in range(n)]
        poles = [(a*math.tan(x))**2 for x in angles]
        weights = [math.sqrt(2)*a/n/math.cos(x)**2 for x in angles]
    return tuple(Skin(w*amplitude, 1/(math.tau*p*high)) for w, p in zip(weights, poles))


def identify(training, reference, limit):
    from .channel import _distributed, _response_error
    from .line_fit import _totals

    # Invert only DC and the first positive training point. At that
    # point the skin term contributes equally to R and X. Reject phase
    # aliases and check the inferred law at all other training points.
    first, data = training[1]
    top = training[-1][0]
    r, g = (x.real for x in _totals(training[0][1]))
    z, y = _totals(data)
    k = z.real-r
    l = (z.imag-k)/(math.tau*first)
    c = y.imag/(math.tau*first)
    if min(r, g, y.real) < -1e-12 or min(k, l, c) <= 0:
        return None
    r, g = max(r, 0.), max(g, 0.)
    td, z0 = math.sqrt(l*c), reference*math.sqrt(l/c)
    if (not 0 < z0 < math.inf or not 0 < td*first < .5
            or any((b[0]-a[0])*td >= .5 for a, b in zip(training, training[1:]))):
        return None

    def predicted(f):
        s = 1j*math.tau*f
        a, b = _distributed(r+s*l+(1+1j)*k*math.sqrt(f/first), y.real+s*c)
        return a, b, b, a

    _response_error(training[1:], predicted, 1e-8, "skin law")
    total = _branches(first, top, k*math.sqrt(top/first)*reference)
    for power in range(9):
        n = 2**power
        # Stay below a half wave per cell, including between samples.
        if td*top >= n/2:
            continue
        root = math.sqrt(r*g)/n
        series = r*reference/n*(math.sinh(root)/root if root else 1.)
        shunt = g/reference/n*(math.tanh(root/2)/root if root else .5)
        branches = tuple(Skin(x.r/n, x.tau) for x in total)
        if (not 0 <= series < math.inf or (shunt and not 0 < 1/shunt < math.inf)
                or not all(0 < x.r < math.inf and 0 < x.r*x.tau < math.inf for x in branches)):
            return None
        model = SkinLine(z0, td, n, series, shunt, branches, g/reference, y.real/reference)

        def response(f):
            return model.response(f, reference)

        try:
            _response_error(training[:1], response, min(1e-12, limit), "DC")
            return model, _response_error(training, response, limit, "fit")
        except ValueError:
            continue
    return None
