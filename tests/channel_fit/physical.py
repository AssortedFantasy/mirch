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


def _check_debye(path, exe, write, ports, refuse, run):
    # A Debye shunt tends to a resistor at infinite frequency. Even
    # with extra low-frequency capacitance, flight uses only C_inf.
    options = dict(mirch=exe, ohms=(50., 50.), delays_s=(0., 0.), max_error=.01)
    grid = [i*1e8 for i in range(61)]
    for base, extra, tau in ((10e-12, .4e-12, 1/(math.tau*5e9)),
                             (7e-12, 1.3e-12, 95e-12)):
        def line(s):
            if not s:
                return 1/101, 100/101, 100/101, 1/101
            z = 1 + s*25e-9 + cmath.sqrt(s/(math.pi*1e8))
            y = s*base + 1/(tau/extra + 1/(s*extra))
            r, t = _propagation(cmath.sqrt(z/y), cmath.exp(-cmath.sqrt(z*y)), 50.)
            return r, t, t, r

        write(path, grid, (50.,), line)
        fit = fit_touchstone(path, **options)
        model = fit.physical
        assert model and fit.gain_bound == 1. and fit.validation_error < .01
        assert abs(model.flight_s-math.sqrt(25e-9*base)) < 1e-20
        assert abs(model.debye_f*2*model.sections/extra-1) < 1e-9
        assert abs(model.debye_tau_s/tau-1) < 1e-9
        assert abs(fit.dc_s[1][0]-100/101) < 1e-12
        deck = fit.subckt("wire") + "Xfit n1 0 n2 0 wire\n"
        for f, row in ports(deck, fit.ohms, "--linear", "50Meg", "5950Meg", "60"):
            error = max(abs(x-y) for x, y in zip(line(1j*math.tau*f), sum(row, [])))
            assert error < .01, (f, error)
        if base == 10e-12:
            # The front launched at 50 ps cannot arrive until 550 ps.
            values = run(deck + """Vd d 0 pwl(0 0 50p 0 100p 2 2n 2)
Rs d n1 50
Rl n2 0 50
.tran to=600p maxstep=5p rtol=1e-6
.measure before v(n2) at=540p
.measure after v(n2) at=600p
""")
            assert abs(values["before"]) < 1e-12 and values["after"] > .5, values
        write(path, grid, (50.,), lambda s: (0.,)*4 if s.imag == math.tau*grid[1] else line(s))
        refuse("withheld", fit_touchstone, path, **options)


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

    # V8-21. A 500 ps line matched at high frequency still reflects
    # immediately. Half its flight per port is not a matched fixture.
    def trace(s):
        if not s:
            return 1/51, 50/51, 50/51, 1/51
        z = 2 + s*25e-9 + cmath.sqrt(s/(math.pi*1e8))
        y = s*10e-12
        r, t = _propagation(cmath.sqrt(z/y), cmath.exp(-cmath.sqrt(z*y)), 50.)
        return r, t, t, r

    grid = [0, *(i*1e6 for i in range(100, 1001, 45))]
    options = dict(mirch=exe, ohms=(50., 50.), max_error=.01)
    write(path, grid, (50.,), trace)
    fit = fit_touchstone(path, **options, delays_s=(0., 0.))
    assert fit.physical and abs(fit.physical.flight_s-500e-12) < 1e-20
    assert fit.gain_bound == 1. and all(b.r > 0 and b.tau > 0 for b in fit.physical.branches)
    deck = fit.subckt("trace") + "Xfit n1 0 n2 0 trace\n"
    for f, row in ports(deck, fit.ohms, "--linear", "102.25Meg", "997.75Meg", "200"):
        expected = trace(1j*math.tau*f)
        error = max(abs(x-y) for x, y in zip(expected, sum(row, [])))
        assert error < .01, (f, error)
    values = run(deck + """Vd d 0 pwl(0 0 50p 0 100p 2)
Rs d n1 50
Rl n2 0 50
.tran to=750p maxstep=5p
.measure before v(n2) at=540p
.measure after v(n2) at=690p
""")
    assert abs(values["before"]) < 1e-12 and values["after"] > .8, values
    refuse("matched", fit_touchstone, path, **options, delays_s=(250e-12,)*2)

    # A sub-octave span with actual 40 ps and 130 ps matched fixtures.
    def measured(s):
        r, t, _, _ = trace(s)
        h = t*cmath.exp(-s*170e-12)
        return r*cmath.exp(-s*80e-12), h, h, r*cmath.exp(-s*260e-12)

    write(path, [0, *(i*1e6 for i in range(500, 801, 15))], (50.,), measured)
    fit = fit_touchstone(path, **options, delays_s=(40e-12, 130e-12))
    assert fit.physical and abs(fit.physical.flight_s-500e-12) < 1e-20

    _check_debye(path, exe, write, ports, refuse, run)
