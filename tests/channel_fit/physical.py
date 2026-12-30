"""Independent AC checks for measured-DC physical candidates."""

import cmath
import math

from mirch.channel import fit_touchstone


def _crystal(s):
    # Two distinct series resonances, different Q and a shunt capacitor.
    y = s*4e-12
    for r, l, f in ((23., .009, 10e6), (71., .033, 10.052e6)):
        y += s/(l*(s*s+(math.tau*f)**2)+s*r)
    return ((1-60*y)/(1+60*y),)


def _propagation(z, h, reference):
    rho = (z-reference)/(z+reference)
    den = 1-(rho*h)**2
    return rho*(1-h*h)/den, h*(1-rho*rho)/den


def _line(s):
    # Sum multiple reflections at each interface in scattering form.
    a, b, d = 0, 1, 0
    for z, t in ((65, 120e-12), (30, 340e-12), (90, 210e-12)):
        r, h = _propagation(z, cmath.exp(-s*t), 60.)
        den = 1-r*d
        a, b, d = a+r*b*b/den, b*h/den, r+d*h*h/den
    return a, b, b, d


def check(path, exe, write, ports, refuse):
    for name, response, n, grid, low, high in (
            ("crystal", _crystal, 1, [0, *range(9900000, 10100001, 1000)], 9900500, 10099500),
            ("step", _line, 2, [i*10e6 for i in range(201)], 5e6, 1995e6)):
        path = path.with_suffix(f".s{n}p")
        options = dict(mirch=exe, ohms=(60.,)*n, delays_s=(0.,)*n, max_error=1e-8)
        write(path, grid, (60.,), response)
        fit = fit_touchstone(path, **options)
        assert fit.physical and fit.gain_bound == 1. and fit.validation_error < 1e-9, fit
        pins = " ".join(f"n{i+1} 0" for i in range(n))
        deck = fit.subckt(name) + f"Xfit {pins} {name}\n"
        for f, row in ports(deck, fit.ohms, "--linear", str(low), str(high), "200"):
            expected = response(1j*math.tau*f)
            error = max(abs(x-y) for x, y in zip(expected, sum(row, [])))
            assert error < 1e-8, (f, error)
        # Change only a withheld point to another passive measurement.
        write(path, grid, (60.,), lambda s: (0.,)*n**2 if s.imag == math.tau*grid[99] else response(s))
        refuse("withheld", fit_touchstone, path, **options)
