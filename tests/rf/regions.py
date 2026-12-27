"""Independent checks of the level-1 MOS region integrals and basis truncation."""

import cmath
import math
from pathlib import Path

HERE = Path(__file__).parent


def lobe(k, b=.399, a=.4):
    """Peak cosine coefficient of max(0, a*cos(t)-b)^2 / 2."""
    arc = math.acos(b/a)

    def window(h):
        return (math.sin(h*arc)/h if h else arc) / math.tau

    return (2 if k else 1)*math.fsum([
        (b*b + a*a/2)*window(k),
        -a*b*(window(k-1) + window(k+1)),
        a*a/4*(window(k-2) + window(k+2))])


def check(run, phasor, close):
    # The transistor conducts at every phase. A tiny reduction from the
    # saturation current fits between both the 16- and 32-point grids.
    deck = (HERE / 'triode.cir').read_text()
    for angle in (5.625, -5.625, 0, 178.3):
        expected = lobe(3)*cmath.exp(3j*math.radians(angle))
        case = deck.replace('5.625', str(angle))
        y = run(case)
        close(y['dc'], -.02+lobe(0), 1e-15)
        close(phasor(y, 'third'), expected, 1e-15)
        # Reversing D/S reverses both the internal current and incidence.
        swapped = run(case.replace('M1 d g 0 0', 'M1 0 g d 0'))
        close(phasor(swapped, 'third'), expected, 1e-15)
        mirror = case.replace('tone(.599 -.4', 'tone(-.599 .4').replace('0 .65', '0 -.65')
        mirror = mirror.replace('nmos', 'pmos').replace('vto=.45', 'vto=-.45')
        close(phasor(run(mirror), 'third'), -expected, 1e-15)

    # Always triode, with a brief source/drain reversal. Here the
    # absolute Vds in channel-length modulation introduces the extra
    # boundary. The overlap capacitor remains on the physical drain.
    reversal = run("""Vd d 0 tone(.399 -.4 1Meg 5.625)
Vg g 0 1.65
M1 d g 0 0 n w=1u l=1u
.model n nmos (level=1 vto=.45 kp=1 lambda=.1 cgd=1p)
.hb freq=1Meg harmonics=3 rtol=1e-7
.measure third_real i(Vd) real k=3
.measure third_imag i(Vd) imag k=3
.measure gate_real i(Vg) real k=1
.measure gate_imag i(Vg) imag k=1
.end
""")
    phase = cmath.exp(1j*math.radians(5.625))
    n = 32768
    angles = (math.tau*(i+.5)/n for i in range(n))
    def source(v):
        return -v*(1.2-.5*v)*(1+.1*abs(v))
    expected = 2*math.fsum(source(.399-.4*math.cos(t))*math.cos(3*t) for t in angles)/n
    close(phasor(reversal, 'third'), expected*phase**3, 1e-14)
    close(phasor(reversal, 'gate'), -1j*math.tau*1e-6*.4*phase, 1e-16)

    # Modulate the gate with an independent phase. Integrate the analytic
    # drain arc over gate phase, then exchange the two Fourier axes.
    two = deck.replace('Vg g 0 .65', 'Vg g 0 tone(.65 10u 1.1Meg 0)')
    two = two.replace('harmonics=3', 'harmonics=3 freq2=1.1Meg harmonics2=1')
    avg = math.fsum(lobe(3, .399 - 1e-5*math.cos(math.tau*i/256)) for i in range(256))/256
    expected = avg*cmath.exp(3j*math.radians(5.625))
    close(phasor(run(two), 'third'), expected, 5e-13)
    swapped = two.replace('freq=1Meg harmonics=3 freq2=1.1Meg harmonics2=1',
                          'freq=1.1Meg harmonics=1 freq2=1Meg harmonics2=3')
    close(phasor(run(swapped.replace('k=3', 'l=3')), 'third'), expected, 5e-13)

    # A fourth-order contact must not exhaust subdivision. Gate overdrive
    # is (1-cos(t))^2, so the current is its square divided by two.
    tangent = run("""Vd d 0 10
V1 a 0 tone(2 -2 1Meg 0)
V2 g a tone(0 .5 2Meg 0)
M1 d g 0 0 n w=1u l=1u
.model n nmos (level=1 vto=.5 kp=1)
.hb freq=1Meg harmonics=5 rtol=1e-7
.measure dc i(Vd) real
.measure third i(Vd) real k=3
.end
""")
    close(tangent['dc'], -35/16)
    close(tangent['third'], .5)

    # A finite load makes the region boundaries depend on the unknown
    # drain voltage. Independently solve the monotone load line at every
    # angle using its quadratic root. No truncation in the voltage basis.
    def current(t):
        over = .30 + .40*math.cos(t)
        if over <= 0:
            return 0.
        saturated = .5*over**2
        if .45 - 5*saturated >= over:
            return -saturated
        u = over + 1/5
        vd = (2*.45/5)/(u + math.sqrt(u*u - 2*.45/5))
        return (vd-.45)/5

    def third(n):
        angles = (math.tau*(i+.5)/n for i in range(n))
        return 2*math.fsum(current(t)*math.cos(3*t) for t in angles)/n

    target = third(32768)
    close(third(16384), target, 1e-12)
    loaded = deck.replace('Vd d 0 tone(.599 -.4 1Meg 5.625)', 'Vd s 0 .45\nR1 s d 5')
    loaded = loaded.replace('Vg g 0 .65', 'Vg g 0 tone(.75 .4 1Meg 0)')
    coarse = phasor(run(loaded), 'third')
    fine = phasor(run(loaded.replace('harmonics=3', 'harmonics=32')), 'third')
    assert abs(coarse) < .007 < target
    close(fine, target, 5e-8)
