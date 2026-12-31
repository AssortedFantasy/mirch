"""Check harmonic truncation separately from phase integration."""

import math

from reference import settle


def check(run, phasor, close):
    # The charge circuit in volts and the flux circuit in milliamps
    # obey the same ODE in phase. In both, the only omitted forcing is
    # reactive. The cubic products are integrated exactly even at H=3.
    def derivative(theta, x):
        return (3*math.cos(theta)-x)/(1+6*x*x)

    target = settle(derivative, math.tau, 16, 4096, [3])[0]
    close(target, settle(derivative, math.tau, 16, 2048, [3])[0], 1e-10)
    for device, readout in [('C1 out 0 Q={1n*(x+2*x*x*x)}', 'out'),
                            ('L1 out 0 Flux={1m*(x+2e6*x*x*x)}', 'in,out')]:
        deck = f"""V1 in 0 tone(0 3 159154.94309189535 0)
R1 in out 1k
{device}
.hb freq=159154.94309189535 harmonics=3
.measure third_real v({readout}) real k=3
.measure third_imag v({readout}) imag k=3
.end
"""
        for grid in ('', ' samples=128'):
            message = run(deck.replace('harmonics=3', 'harmonics=3'+grid), 'E_HB_ORDER')
            assert 'third_real' in message and 'harmonics=5' in message, message
        y = run(deck.replace('harmonics=3', 'harmonics=63'), probe='compared')
        close(phasor(y, 'third'), target, 1e-9)

    # Solve x+x^3 = u explicitly at each phase, then take the Fourier
    # coefficient of the weak spur. A passive prefix forces port reduction.
    def voltage(u):
        return 2/math.sqrt(3)*math.sinh(math.asinh(1.5*math.sqrt(3)*u)/3)

    def spur(n):
        angles = [math.tau*i/n for i in range(n)]
        return 2/n**2 * math.fsum(voltage(.3*math.cos(a)+math.cos(b))*math.cos(2*a-b)
                                  for a in angles for b in angles)

    target = spur(128)
    close(target, spur(256), 1e-11)
    deck = """V1 a 0 tone(0 .3 1Meg 0)
V2 in a tone(0 1 1.03Meg 0)
R1 in out 1k
B1 out 0 I={1m*v(out)^3}
.hb freq=1Meg harmonics=2 freq2=1.03Meg harmonics2=2
.measure spur v(out) real k=-2 l=1
.end
"""
    ladder = ''.join(f'Rw{i} w{i} 0 1k\n' for i in range(24))
    for prefix in ('', ladder):
        message = run(prefix + deck, 'E_HB_ORDER')
        assert 'spur (k=-2, l=1)' in message and 'harmonics2=4' in message, message
    fine = deck.replace('harmonics=2', 'harmonics=9').replace('harmonics2=2', 'harmonics2=13')
    y = run(fine)
    close(y['spur'], target, 2e-6)
