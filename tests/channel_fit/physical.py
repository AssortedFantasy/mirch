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


def _skin(s):
    # A 400 ps, 55 ohm trace referred to 60 ohms. Model the skin
    # term by a continuum and sum the front/back reflection series.
    if not s:
        r = .4/(120+.4)
        return r, 1-r, 1-r, r
    z = .4 + s*22e-9 + 1.7*cmath.sqrt(s/(math.pi*1e8))
    y = 6e-6 + s*(400e-12/55)
    r, t = _propagation(cmath.sqrt(z/y), cmath.exp(-cmath.sqrt(z*y)), 60.)
    return r, t, t, r


def check(path, exe, write, ports, refuse, run):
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
        if n == 2:
            # Flight takes 670 ps. Before the first echo, multiply the
            # incident step by each junction's voltage transmission.
            values = run(deck + """Vd d 0 pwl(0 0 50p 0 100p 2)
Rs d n1 60
Rl n2 0 60
.tran to=900p maxstep=5p
.measure before v(n2) at=710p
.measure plateau v(n2) at=850p
""")
            expected = (2*65/125)*(2*30/95)*(2*90/120)*(2*60/150)
            assert abs(values["before"]) < 1e-12
            assert abs(values["plateau"]-expected) < 1e-9, values
        # Change only a withheld point to another passive measurement.
        write(path, grid, (60.,), lambda s: (0.,)*n**2 if s.imag == math.tau*grid[99] else response(s))
        refuse("withheld", fit_touchstone, path, **options)

    # The DC measurement omits the leakage inferred at positive
    # frequencies. The synthesized circuit must honor the DC measurement.
    grid = [i*1e8 for i in range(201)]
    write(path, grid, (60.,), _skin)
    options = dict(mirch=exe, ohms=(60., 60.), delays_s=(0., 0.), max_error=.01)
    fit = fit_touchstone(path, **options)
    assert abs(fit.physical.flight_s-400e-12) < 1e-20 and fit.gain_bound == 1.
    assert abs(fit.physical.band_g_siemens-6e-6) < 1e-12
    assert abs(fit.dc_s[0][0]-_skin(0)[0]) < 1e-12
    deck = fit.subckt("wire") + "Xfit n1 0 n2 0 wire\n"
    for f, row in ports(deck, fit.ohms, "--linear", "50Meg", "19950Meg", "35"):
        expected = _skin(1j*math.tau*f)
        error = max(abs(x-y) for x, y in zip(expected, sum(row, [])))
        assert error < .01, (f, error)
    # The first reflection occurs at the near end. Splitting the through
    # delay between matched port fixtures would advance that reflection.
    refuse("matched", fit_touchstone, path, **dict(options, delays_s=(200e-12,)*2))
    write(path, grid, (60.,), lambda s: (0.,)*4 if s.imag == math.tau*grid[1] else _skin(s))
    refuse("withheld", fit_touchstone, path, **options)
