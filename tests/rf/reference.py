"""Independent time-domain and quadrature references for the RF decks."""

import cmath
from math import copysign, cos, expm1, fsum, pi, sin, tanh, tau


def mixer(gain, rf=101e6, samples=16384):
    """Real Fourier series of the LO, then the analytic RC response."""
    def peak(n):
        if not gain:
            return float(n == 1)
        phases = (tau * (i + .5) / samples for i in range(samples))
        return (2 / samples) * fsum(tanh(gain*cos(t)) * cos(n*t) for t in phases)

    # Negative RF sideband of third LO harmonic, negative LO sideband of RF.
    return (5e-3*peak(1)*1j / (1 + 1j*(rf-100e6)/1e6),
            5e-3*peak(3)*cmath.exp(-210j*pi/180) / (1 + 1j*(300e6-rf)/1e6))


def settle(ode, period, cycles, samples, bins):
    """Classical RK4 in seconds, Fourier analysis on only the final period."""
    dt = period/samples
    v = 0.
    for cycle in range(cycles):
        wave = []
        for i in range(samples):
            if cycle == cycles-1:
                wave.append(v)
            t = dt*i
            a = dt*ode(t, v)
            b = dt*ode(t+dt/2, v+a/2)
            c = dt*ode(t+dt/2, v+b/2)
            d = dt*ode(t+dt, v+c)
            v += (a+2*b+2*c+d)/6
    return [(1 if k == 0 else 2)/samples *
            complex(fsum(y*cos(tau*k*i/samples) for i, y in enumerate(wave)),
                    -fsum(y*sin(tau*k*i/samples) for i, y in enumerate(wave)))
            for k in bins]


def diode(samples=2048):
    vt = 300.15 * 1.380649e-23 / 1.602176634e-19

    def ode(t, v):
        source = .5 + .1*cos(tau*10e6*t+pi/9)
        return ((source-v)/1000 - 1e-12*expm1(v/vt))/10e-12
    return settle(ode, 1e-7, 4, samples, [0, 1, 2])


def switch(samples=40000, *, load=1000, cycles=4, near=False):
    frequency = 100.01e6 if near else 101e6

    def ode(t, v):
        rf = .01*cos(tau*frequency*t+pi/6)
        swing = abs(rf-v)
        overdrive = max(0., .4*cos(tau*100e6*t-pi/3) - min(rf, v))
        channel = min(overdrive, swing)
        current = .005*channel*(overdrive-.5*channel)*(1+.04*swing)
        return (copysign(current, rf-v) - v/load) / 159.15494309189535e-12
    if near:
        return settle(ode, 100e-6, cycles, samples, [0, 1, 19999, 10001])
    return settle(ode, 1e-6, cycles, samples, [0, 1, 199, 101])


if __name__ == '__main__':
    for count in [1, 2, 4]:
        print("diode", diode(2048*count))
        print("switch", switch(20000*count))
        print("mixer", mixer(16, samples=8192*count))
