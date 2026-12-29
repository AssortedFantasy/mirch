"""Lossless transmission lines in linear, driven and reduced harmonic balance."""

import cmath
from fractions import Fraction
import math
from pathlib import Path

HERE = Path(__file__).parent


def check(run, phasor, close):
    # A matched source absorbs all returns. A 100 ohm load scales the
    # incident wave by 1 + Gamma = 4/3, independently of the return nodes.
    # Use exact integer arithmetic on the parsed floats for long flights.
    for freq, delay in [(1., .25), (1., .5), (1., 1.), (250e6, 1e-9),
                        (2.**52+123456789, 1.+987654321*2.**-52)]:
        turns = Fraction(freq)*Fraction(delay) % 1
        t = cmath.exp(-1j*math.tau*float(turns))
        deck = f"""Vn n 0 -.1
Vm m 0 .7
V1 s n tone(1 1 {freq} 0)
Rs s a 50
T1 a n b m z0=50 td={delay}
Rl b m 100
.hb freq={freq} harmonics=1
.measure dc v(b,m) real
.measure load_real v(b,m) real k=1
.measure load_imag v(b,m) imag k=1
.measure input_real i(V1) real k=1
.measure input_imag i(V1) imag k=1
.end
"""
        y = run(deck, method='hb-linear')
        close(y['dc'], 2/3)
        close(phasor(y, 'load'), t*2/3)
        close(phasor(y, 'input'), -(1-t*t/3)/100)
        ac = deck.replace(f'tone(1 1 {freq} 0)', 'dc 1 ac 1').replace('.hb ', '.ac ')
        z = run(ac.replace(' harmonics=1', '').replace(' k=1', ''), method='ac-line')
        close(phasor(z, 'load'), t*2/3)

    # One stored mode has a negative frequency. A single-axis delay or
    # an absolute-frequency stamp rotates the difference tone incorrectly.
    mixer = run("""Vmix src 0 mix(10m 101Meg 30 100Meg -60 0)
Rs src a 50
Tx a 0 out 0 z0=50 td=79n
Rl out 0 50
.hb freq=100Meg harmonics=1 freq2=101Meg harmonics2=1
.measure if_real v(out) real k=-1 l=1
.measure if_imag v(out) imag k=-1 l=1
.measure sum_real v(out) real k=1 l=1
.measure sum_imag v(out) imag k=1 l=1
.end
""")
    close(phasor(mixer, 'if'), .0025j*cmath.exp(-1j*math.tau*.079))
    close(phasor(mixer, 'sum'), .0025*cmath.exp(-1j*(math.pi/6+math.tau*.079*201)))

    # An open circuit driven by an ideal voltage at exact quarter-wave
    # has no finite solution. A finite load or resolved detuning does.
    for freq, delay, code in [(1, .25, 'E_SINGULAR'), (250e6, 1e-9, 'E_LINE_POLE')]:
        common = f'T1 a 0 b 0 z0=50 td={delay}\n'
        ac = f'V1 a 0 ac 1\n{common}.ac freq={freq}\n.measure load v(b) real\n'
        hb = (f'V1 a 0 tone(0 1 {freq} 0)\n{common}.hb freq={freq} harmonics=1\n'
              '.measure load v(b) real k=1\n')
        for deck in (ac, hb):
            run(deck, code)
            shifted = run(deck.replace(f'td={delay}', f'td={delay*1.0001}'))
            close(shifted['load'], 1/math.cos(math.tau*.25*1.0001), 1e-7)

    # Adding an unrelated nonlinear device changes the solve and adding
    # a passive interior changes the reduction. Neither resolves the pole.
    diode = "Vother other 0 .1\nD1 other 0 d\n.model d d is=1p\n"
    ladder = "".join(f"R{i} p{i} 0 1k\n" for i in range(20))
    for prefix in (diode, ladder + diode):
        run(prefix+hb, 'E_LINE_POLE')
        close(run(prefix+"Rload b 0 100\n"+hb)['load'], 0.)

    # A nonlinear load anchors the same line. With one retained tone,
    # the odd load has no DC, and the quarter-wave line prescribes the
    # peak sine component of its current. Project Shockley's law on an
    # independent odd-size grid using the returned voltage.
    y = run("""V1 a 0 tone(0 100u 250Meg 0)
T1 a 0 b 0 z0=50 td=1n
D1 b 0 d
D2 0 b d
.model d d is=1u
.hb freq=250Meg harmonics=1
.measure re v(b) real k=1
.measure im v(b) imag k=1
""")
    close(y['re'], 0.)
    vt = 300.15 * 1.380649e-23 / 1.602176634e-19
    sine = (math.sin(math.tau*i/127) for i in range(127))
    peak = 4e-6*math.fsum(s*math.sinh(-s*y['im']/vt) for s in sine)/127
    close(peak, 100e-6/50)

    # Each saturated MOS draws beta/2*(.2 + .1*cos(t))^2. At each
    # harmonic, the source sees the sum of the two delayed currents.
    deck = (HERE / 'cancellation.cir').read_text()
    for delay in (3.25e-9, 3.35e-9):
        def draw(h, peak):
            return -peak*sum(cmath.exp(1j*h*(math.radians(20)-math.tau*1e8*dt))
                             for dt in (.75e-9, delay))

        # Also split the second line into 30 equal sections. A dormant
        # transistor on the first near end keeps both its ports in Newton.
        nodes = ['b']+[f'p{i}' for i in range(1, 30)]+['right']
        chain = '\n'.join(f'Tx{i} {a} 0 {b} 0 z0=50 td={delay/30}'
                          for i, (a, b) in enumerate(zip(nodes, nodes[1:])))
        reduced = 'M0 a 0 0 0 n w=1u l=1u\n'+deck.replace('T2 b 0 right 0 z0=50 td=3.25n', chain)
        for y in (run(deck.replace('3.25n', str(delay)), method='hb-newton'),
                  run(reduced, method='hb-ports')):
            close(y['draw'], -.00045)
            close(phasor(y, 'fundamental'), draw(1, .0002))
            close(phasor(y, 'second'), draw(2, .000025))
            close(y['local'], .00125)
            assert (y['second'] < 1e-6) == (delay == 3.25e-9)
