"""Independent checks of the level-1 MOS region integrals and basis truncation."""

import cmath
import math
from pathlib import Path

from reference import settle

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


def limiter(run, phasor, close):
    # The conducting window falls between points on both 16 and 32
    # phase grids. Integrate (0.4*cos(theta)-0.399)/1000 on its support.
    deck = """Vdrive g 0 tone(0 .4 1Meg 5.625)
B1 y 0 I=limit((v(g)-.399)/1000,0,1m)
Vm y 0 0
.hb freq=1Meg harmonics=3 rtol=1e-7
.measure third_real i(Vm) real k=3
.measure third_imag i(Vm) imag k=3
.end
"""
    a = math.acos(.399/.4)
    peak = -2e-3/math.pi*(.2*(math.sin(2*a)/2+math.sin(4*a)/4)-.399*math.sin(3*a)/3)
    target = peak*cmath.exp(3j*math.radians(5.625))
    ladder = ''.join(f'Rw{i} w{i} 0 1k\n' for i in range(24))
    for prefix in ('', ladder):
        for law in ('(v(g)-.399)/1000,0,1m', '1m*v(g),1m,.399m'):
            y = run(prefix + deck.replace('(v(g)-.399)/1000,0,1m', law))
            close(phasor(y, 'third'), target, 1e-16)

    # A loaded limiter moves its own clipping points. Verify the settled
    # third harmonic by integrating the RC equation in phase.
    loaded = """V1 in 0 tone(0 2.1 100Meg 0)
R1 in out 500
B1 out 0 I=limit(10m*v(out),-1m,1m)
C1 out 0 1p
.hb freq=100Meg harmonics=3 rtol=1e-6
.measure third_real v(out) real k=3
.measure third_imag v(out) imag k=3
.end
"""

    def derivative(t, v):
        drop = max(-.5, min(5*v, .5))
        return (2.1*math.cos(t)-v-drop)/(.05*math.tau)

    message = run(loaded, 'E_HB_ORDER')
    assert 'third_real' in message and 'harmonics=5' in message, message
    y = run(loaded.replace('harmonics=3', 'harmonics=31'))
    target = settle(derivative, math.tau, 4, 16384, [3])[0]
    close(target, settle(derivative, math.tau, 4, 32768, [3])[0], 1e-7)
    close(phasor(y, 'third'), target, 2e-4)

    # Two-tone clipping used to exhaust a million quadrature points.
    # At (5,3) the spur is still 7% high despite a small order shift.
    two = loaded.replace('V1 in 0', 'V2 a 0 tone(0 .1 105Meg 0)\nV1 in a')
    two = two.replace('harmonics=3', 'harmonics=5 freq2=105Meg harmonics2=3')
    two = two.replace('.end', '.measure spur v(out) mag k=2 l=-1\n.end')
    spur = '\n'.join(line for line in two.splitlines() if 'third' not in line)
    message = run(spur, 'E_HB_ORDER')
    assert 'spur (k=2, l=-1)' in message and 'harmonics2=5' in message, message

    def beat(t, v):
        drop = max(-.5, min(5*v, .5))
        return (2.1*math.cos(20*t)+.1*math.cos(21*t)-v-drop)/(.0025*math.tau)

    target = settle(beat, math.tau, 2, 65536, [60, 19])
    for a, b in zip(target, settle(beat, math.tau, 2, 32768, [60, 19])):
        close(a, b, 5e-8)
    y = run(two.replace('harmonics=5', 'harmonics=13'), probe='compared')
    close(phasor(y, 'third'), target[0], 4e-4)
    close(y['spur'], abs(target[1]), 3e-5)


def check(run, phasor, close):
    limiter(run, phasor, close)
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
    message = run(loaded, 'E_HB_ORDER')
    assert 'third_real (k=3, l=0)' in message and 'harmonics=5' in message, message
    coarse = complex(*map(float, message.split('from (')[1].split(')')[0].split(',')))
    fine = phasor(run(loaded.replace('harmonics=3', 'harmonics=32')), 'third')
    assert abs(coarse) < .007 < target
    close(fine, target, 5e-8)

    # A stronger LO and faster output pole require both axes to refine.
    # Check the load differential equation directly over two beat periods.
    # Reversing the axes also transposes the panel sweep and slope bins.
    mixer = """Vrf in 0 tone(0 .1 110Meg 30)
Vlo lo 0 tone(.9 .9 100Meg 0)
M1 in lo out 0 nsw w=40u l=1u
.model nsw nmos (level=1 vto=.4 kp=1m lambda=.05)
R1 out 0 500
C1 out 0 1p
.hb freq=100Meg harmonics=1 freq2=110Meg harmonics2=1 rtol=1e-7
.measure if_real v(out) real k=-1 l=1
.measure if_imag v(out) imag k=-1 l=1
.end
"""
    refusal = run(mixer, 'E_HB_ORDER')
    assert 'MOS terminal' in refusal and 'at out capture' in refusal, refusal

    # Adding an isolated junction with a private state cannot change
    # this result, even when the passive network is eliminated.
    diode = """Vaux a 0 tone(0 .1 100Meg 0)
Daux a b dd
Raux b 0 1k
.model dd d (is=1e-14 rs=10 cjo=1p)
"""
    ladder = ''.join(f'Rw{i} w{i} 0 1k\n' for i in range(24))
    for prefix in (diode, ladder + diode):
        message = run(prefix + mixer, 'E_HB_ORDER')
        assert 'MOS terminal' in message and 'at out capture' in message, message

    def ode(t, v):
        rf = .1*math.cos(math.tau*110e6*t+math.pi/6)
        g = .5+.9*math.cos(math.tau*100e6*t)
        current = .02*(max(0, g-v)**2-max(0, g-rf)**2)*(1+.05*abs(rf-v))
        return (current-v/500)*1e12

    target = settle(ode, 1e-7, 2, 16384, [1])[0]
    close(target, settle(ode, 1e-7, 2, 8192, [1])[0], 2e-8)
    axes = 'freq=100Meg harmonics=1 freq2=110Meg harmonics2=1'
    fine = mixer.replace(axes, 'freq=100Meg harmonics=13 freq2=110Meg harmonics2=3')
    reverse = mixer.replace(axes, 'freq=110Meg harmonics=3 freq2=100Meg harmonics2=13')
    y = phasor(run(fine), 'if')
    close(y, target, 7e-6)
    close(y, phasor(run(reverse.replace('k=-1 l=1', 'k=1 l=-1')), 'if'), 1e-12)
    check_switches(run, phasor, close, mixer, axes)


def check_switches(run, phasor, close, mixer, axes):
    # With body effect the active source can move from reverse to
    # forward body bias. Integrate the signed channel law in time.
    def channel(rf, gate, v, gamma):
        s = min(rf, v)
        root = math.sqrt(.6)
        shift = gamma*(math.sqrt(.6+s)-root if s >= 0 else s/(2*root))
        over = max(0., gate-.4-s-shift)
        drop = min(over, abs(rf-v))
        return math.copysign(.04*drop*(over-.5*drop)*(1+.05*abs(rf-v)), rf-v)

    def body_ode(t, v):
        rf = .1*math.cos(math.tau*110e6*t+math.pi/6)
        gate = .9+.9*math.cos(math.tau*100e6*t)
        return (channel(rf, gate, v, .4)-v/500)*1e12

    body = mixer.replace('lambda=.05', 'lambda=.05 gamma=.4 phi=.6')
    coarse = body.replace(axes, 'freq=100Meg harmonics=7 freq2=110Meg harmonics2=2')
    fine = body.replace(axes, 'freq=100Meg harmonics=13 freq2=110Meg harmonics2=3')
    target = settle(body_ode, 1e-7, 2, 16384, [1])[0]
    y = phasor(run(coarse), 'if')
    close(y, target, 115e-6)
    close(phasor(run(fine), 'if'), target, 6e-6)
    # The mirrored circuit exchanges drain and source as well.
    mirror = coarse.replace('in lo out', 'out lo in').replace('nmos', 'pmos')
    mirror = mirror.replace('vto=.4', 'vto=-.4').replace('0 .1 ', '0 -.1 ')
    mirror = mirror.replace('.9 .9 ', '-.9 -.9 ')
    close(phasor(run(mirror), 'if'), -y, 1e-12)
    # A weak shunt diode changes the load without removing the cuts.
    shunt = coarse.replace('R1 out', 'D1 out 0 df\n.model df d (is=1n)\nR1 out')
    assert 1e-7 < abs(phasor(run(shunt), 'if')-y) < 2e-7

    # Both channels switch on a common load. At (11,2) the final
    # independent projection used to exceed a million samples.
    differential = """Vrfp p 0 tone(0 .1 110Meg 0)
Vrfn n 0 tone(0 -.1 110Meg 0)
Vlop gp 0 tone(.9 .9 100Meg 0)
Vlon gn 0 tone(.9 -.9 100Meg 0)
M1 p gp out 0 nsw w=40u l=1u
M2 n gn out 0 nsw w=40u l=1u
.model nsw nmos (level=1 vto=.4 kp=1m lambda=.05)
R1 out 0 500
C1 out 0 1p
.hb freq=100Meg harmonics=11 freq2=110Meg harmonics2=2 rtol=1e-7
.measure if_real v(out) real k=-1 l=1
.measure if_imag v(out) imag k=-1 l=1
.measure dc v(out) real
.end
"""

    def differential_ode(t, v, gamma=0):
        rf = .1*math.cos(math.tau*110e6*t)
        lo = .9*math.cos(math.tau*100e6*t)
        return (channel(rf, .9+lo, v, gamma)+channel(-rf, .9-lo, v, gamma)-v/500)*1e12

    dc, target = settle(differential_ode, 1e-7, 2, 16384, [0, 1])
    result = run(differential)
    close(phasor(result, 'if'), target, 1e-6)
    close(result['dc'], dc, .5e-6)

    # The body law creates many candidate cuts on both transistors.
    # Only roots on the active branch need a panel of their own.
    both = differential.replace('lambda=.05', 'lambda=.05 gamma=.4 phi=.6')
    target = settle(lambda t, v: differential_ode(t, v, .4), 1e-7, 2, 16384, [1])[0]
    close(abs(phasor(run(both), 'if')), abs(target), 1.5e-6)
