"""Exercise signed-tone, nonlinear and failure paths in harmonic balance through the CLI."""

import cmath
import json
import math
from pathlib import Path
import subprocess
import sys

from reference import diode, mixer, switch
import regions
import order
import lines

HERE = Path(__file__).parent


def run(deck, fail=None, method=None, probe=None):
    cmd = subprocess.run([sys.argv[1], '-'], input=deck, capture_output=True, text=True)
    result = json.loads(cmd.stdout)
    if fail:
        assert cmd.returncode and result['error']['code'] == fail, (deck, result)
        return result['error']['message']
    assert cmd.returncode == 0 and result['status'] == 'ok', (deck, result)
    if probe:
        assert result['stats']['hb_order_probe'] == probe, result
    if method:
        assert result['stats']['method'] == method, result
    return {key: value['value'] for key, value in result['results'].items()}


def phasor(y, key):
    return complex(y[key + '_real'], y[key + '_imag'])


def close(a, b, tol=1e-13):
    assert abs(a-b) < tol, (a, b, abs(a-b), tol)


def resonance():
    deck = (HERE / 'resonator.cir').read_text()
    y = run(deck)
    close(complex(y['re'], y['im']), 1, 1e-9)
    close(y['amps'], -100, 1e-7)
    close(y['cap'], 10000, 1e-6)
    y = run(deck.replace('10m', '10').replace('15915494.309189534', '31830988.618379068'))
    close(complex(y['re'], y['im']), 1/(1+15j))
    # A cycle-difference stopping rule of 0.001 would claim convergence here.
    decay = math.pi/10000
    envelope = math.exp(-1000*decay)
    assert envelope > .73 and envelope*(1-math.exp(-decay)) < .001


def tiny_drop():
    # The 1 aV wire drop is below a double-precision ulp at either endpoint.
    y = run("""V1 in 0 tone(1 1 1Meg 30)
Rwire in out 1e-12
R1 out 0 1Meg
.hb freq=1Meg harmonics=1
.measure drop v(in,out) mag k=1
.measure current i(V1) mag k=1
.measure drop_dc v(in,out) real
.measure current_dc i(V1) real
.end
""")
    close(y['drop'], 1e-18, 1e-27)
    close(y['drop_dc'], 1e-18, 1e-27)
    close(y['current'], 1e-6, 1e-15)
    close(y['current_dc'], -1e-6, 1e-15)
    y = run("""I1 0 n tone(-1m 1m 1Meg 90)
R1 n 0 1k
.hb freq=1Meg harmonics=2
.measure voltage v(n) imag k=1
.measure bias v(n) real
.end
""")
    close(y['voltage'], 1.)
    close(y['bias'], -1.)
    # Reverse element order and add a diode. Independently integrate
    # its fundamental current at a prescribed 100 mV peak bias. The
    # actual drop on the way to the diode is about 0.1 aV.
    y = run("""V1 in 0 tone(0 .1 1Meg 30)
R1 out 0 1Meg
Rwire in out 1e-12
D1 out 0 j
.model j d (is=1p)
.hb freq=1Meg harmonics=2 rtol=1e-8
.measure drop v(in,out) mag k=1
.measure current i(V1) mag k=1
.end
""")
    vt = 300.15 * 1.380649e-23 / 1.602176634e-19
    angles = (math.cos(math.tau*i/2048) for i in range(2048))
    expected = 1e-7 + 2e-12/2048 * math.fsum(math.expm1(.1*u/vt)*u for u in angles)
    close(y['current'], expected, 1e-16)
    close(y['drop'], expected*1e-12, 1e-28)


def mixing():
    deck = (HERE / 'mixer.cir').read_text()
    for gain in [0, 16]:
        for rf in [101e6, 100.01e6]:
            expected = mixer(gain, rf)
            case = deck.replace('101Meg', str(rf)).replace('-60 16)', f'-60 {gain})')
            for actual in [run(case), run(case.replace('freq=100Meg harmonics=5 '
                         f'freq2={rf} harmonics2=1', f'freq={rf} harmonics=1 '
                         'freq2=100Meg harmonics2=5 samples=128')
                         .replace('k=-1 l=1', 'k=1 l=-1').replace('k=3 l=-1', 'k=-1 l=3'))]:
                close(phasor(actual, 'if'), expected[0])
                close(phasor(actual, 'spur'), expected[1])
    resonant = deck.replace('101Meg', '200Meg')
    run(resonant, 'E_HB_COLLISION')
    run(deck.replace('mix(10m 101Meg 30 100Meg -60 16)', 'pwl(0 0 1 1)'), 'E_ANALYSIS')


def behavioral():
    readout = """.measure y_real v(y) real k=1
.measure y_imag v(y) imag k=1
.measure dc v(y) real
.end
"""
    # TONE is a cosine. A rate leads by 90 degrees and has zero DC,
    # even when synthesizing the input would round away its entire swing.
    source = """Vin in 0 tone(0 1 1Meg 0)
B1 y 0 V={100n*ddt(v(in))}
R2 y 0 1k
.hb freq=1Meg harmonics=3
""" + readout
    for bias in (0, 1e17):
        y = run(source.replace('tone(0 ', f'tone({bias} '))
        close(phasor(y, 'y'), .1j*math.tau)
        close(y['dc'], 0.)

    # The stored difference mode has negative physical frequency.
    # Insert a passive interior ahead of all nonlinear coordinates.
    ladder = ''.join(f'Rw{i} p{i} 0 1k\n' for i in range(24))
    mix = source.replace('tone(0 1 1Meg 0)', 'mix(2 1Meg 20 1.1Meg -10 0)')
    mix = mix.replace('harmonics=3', 'harmonics=1 freq2=1.1Meg harmonics2=1')
    for prefix, method in [('', 'hb-newton'), (ladder, 'hb-ports')]:
        for l in (-1, 1):
            y = run(prefix + mix.replace('k=1', f'k=1 l={l}'), method=method)
            expected = .1j*math.tau*(1 + 1.1*l)*cmath.exp(1j*math.radians(20-10*l))
            close(phasor(y, 'y'), expected)

    # KCL at x after substituting the output law leaves an 80 pF
    # effective capacitance. Integrate this scalar ODE in phase by RK4.
    feedback = """Vin in 0 tone(0 1 1Meg 0)
R1 in x 1k
C1 x 0 100p
B1 y 0 V={.5*tanh(2*v(x)) + 100n*ddt(v(x))}
R2 y x 5k
.hb freq=1Meg harmonics=7
""" + readout

    def slope(theta, x):
        return (math.cos(theta) - 1.2*x + .1*math.tanh(2*x))/(.08*math.tau)

    n = 4096
    step = math.tau/n
    x = 0.
    samples = []
    for i in range(5*n):
        theta = (i % n)*step
        a = slope(theta, x)
        if i >= 4*n:
            samples.append(.5*math.tanh(2*x) + .1*math.tau*a)
        b = slope(theta + step/2, x + step*a/2)
        c = slope(theta + step/2, x + step*b/2)
        d = slope(theta + step, x + step*c)
        x += step*(a + 2*b + 2*c + d)/6
    fundamental = 2/n*sum(v*cmath.exp(-1j*i*step) for i, v in enumerate(samples))
    close(max(samples), .819463, 1e-6)
    close(phasor(run(feedback), 'y'), fundamental, 3e-7)
    fine = feedback.replace('harmonics=7', 'harmonics=15 rtol=1e-8')
    close(phasor(run(fine), 'y'), fundamental, 3e-12)

    # Open loop either leaves a free integration constant or has no
    # periodic solution. A closed loop determines the mean regardless
    # of the transient initial condition or where the gain is applied.
    integral = source.replace('100n*ddt(v(in))', '1e6*idt(v(in),0)')
    for bias in (0, .75):
        deck = integral.replace('tone(0 ', f'tone({bias} ')
        run(deck, 'E_ANALYSIS')
        for law in ('1e6*idt(v(in,y),2u)', 'idt(1e6*v(in,y),2)'):
            loop = deck.replace('1e6*idt(v(in),0)', law)
            y = run(loop)
            close(y['dc'], bias)
            close(phasor(y, 'y'), 1/(1+1j*math.tau))
    # Squaring the tone generates both DC and a second harmonic.
    squared = integral.replace('1e6*idt(v(in),0)', 'idt(1e6*(v(in)*v(in)-v(y)),2)')
    y = run(squared.replace('k=1', 'k=2'))
    close(y['dc'], .5)
    close(phasor(y, 'y'), .5/(1+2j*math.tau))
    # The DC integrator equation is well posed. An unrelated ideal
    # quarter-wave pole must still receive its own diagnosis.
    pole = 'Vs a 0 tone(0 1 1 0)\nT1 a 0 z 0 z0=50 td=.25\n'
    run(pole + loop.replace('1Meg', '1'), 'E_SINGULAR')


def coherent_drives():
    # The second and third tones share a 1 MHz period. The relative phases
    # are meaningful and must remain coherent after superposition.
    deck = """I1 0 n tone(.1 2 2Meg 90)
I2 0 n tone(-.1 3 3Meg 45)
I3 0 n tone(0 2 2Meg -90)
R1 n 0 1
.hb freq=1Meg harmonics=3
.measure third_real v(n) real k=3
.measure third_imag v(n) imag k=3
.measure second v(n) mag k=2
.measure dc v(n) real
.end
"""
    y = run(deck)
    close(phasor(y, 'third'), 3*cmath.exp(1j*math.pi/4))
    close(y['second'], 0.)
    close(y['dc'], 0.)
    run(deck.replace('3Meg', '3000000.000000001'), 'E_RANGE')
    run(deck.replace('3Meg', '4Meg'), 'E_RANGE')
    # Both independent axes can carry harmonics at once.
    two = deck.replace('2Meg', '2.2Meg').replace('harmonics=3',
                'harmonics=3 freq2=1.1Meg harmonics2=2').replace('k=2', 'l=2')
    z = run(two.replace('I3 0 n tone(0 2', 'I3 0 n tone(0 1'))
    close(phasor(z, 'third'), phasor(y, 'third'))
    close(z['second'], 1.)


def coherent_null():
    # Opposing drives cancel. The weak source between them must survive
    # at DC and on both quadratures, regardless of source ordering.
    for phase in [0, 45, 90, 177, -315]:
        a = f'I1 0 n tone(1 1 2Meg {phase})'
        b = f'I2 0 n tone(-1 1 2Meg {phase-180})'
        weak = 'I3 0 n tone(1f 1f 2Meg 30)'
        for sources in [(a, weak, b), (b, a, weak)]:
            y = run('\n'.join(sources)+"""
R1 n 0 1T
.hb freq=1Meg harmonics=2
.measure dc v(n) real
.measure ac_real v(n) real k=2
.measure ac_imag v(n) imag k=2
.end
""")
            close(y['dc'], .001, 1e-17)
            close(phasor(y, 'ac'), .001*cmath.exp(1j*math.pi/6), 1e-17)


def cutoff():
    # Gate overdrive is .4*cos(theta)-.399. Both the initial 16 phases and
    # the first 32-phase check sample exclusively the nonconducting region.
    # Integrate beta*overdrive^2/2 analytically on [-angle,angle].
    angle = math.acos(.399/.4)
    assert angle < math.radians(5.625)
    integral = ((.399**2 + .4**2/2)*angle - 2*.399*.4*math.sin(angle)
                + .4**2*math.sin(2*angle)/4)
    expected = integral / math.tau
    deck = (HERE / 'cutoff.cir').read_text()
    close(run(deck)['dc'], -expected, 1e-13)
    mirror = deck.replace('d 0 1', 'd 0 -1').replace('tone(.051 .4', 'tone(-.051 -.4')
    mirror = mirror.replace('nmos', 'pmos').replace('vto=.45', 'vto=-.45')
    close(run(mirror)['dc'], expected, 1e-13)


def current_scale():
    # Saturated MOS, overdrive a*cos(theta)-b. Integrate cos(k*theta)
    # on the conducting arc, then shift k by the modes of overdrive^2/2.
    a, b = .427, .5366-.332
    arc = math.acos(b/a)

    def window(k):
        return (math.sin(k*arc)/k if k else arc) / math.tau

    def mode(k):
        mean = ((b*b+a*a/2)*window(k) - a*b*(window(k-1)+window(k+1))
                + a*a/4*(window(k-2)+window(k+2)))
        return (2 if k else 1)*mean*cmath.exp(1j*k*math.radians(-3.36))

    # Even with the load the truncated voltage stays in saturation:
    # each two-sided current coefficient is bounded by the mean.
    assert 1 - 9*.2*89*mode(0).real > a-b
    for kp, loaded in [(.89, False), (89, False), (8.9e6, False),
                       (8.9e-16, False), (8.9e-16, True), (89, True)]:
        supply = f'Vd in 0 1\nR1 in d {.2*89/kp}' if loaded else 'Vd d 0 1'
        probes = ''.join(f'.measure h{k}_{part} i(Vd) {part} k={k}\n'
                         for k in range(5) for part in ['real', 'imag'])
        deck = f"""Vg g 0 tone(.332 .427 3.109Meg -3.36)
{supply}
M1 d g 0 0 n w=1u l=1u
.model n nmos (level=1 vto=.5366 kp={kp} lambda=0)
.hb freq=3.109Meg harmonics=4 rtol=1e-7
.measure drain v(d) mag k=1
{probes}.end
"""
        y = run(deck)
        for k in range(5):
            close(phasor(y, f'h{k}')/(-kp), mode(k), 1e-9 if kp < 1e-12 else 1e-11)
        if loaded:
            close(y['drain'], .2*89*abs(mode(1)), 1e-10)
        elif kp == 8.9e-16:
            # A much stronger device on the same gate is always on.
            # Its exactly quadratic response cannot set the weak row's scale.
            mixed = run("""Vs s 0 1
M2 s g 0 0 strong w=1u l=1u
.model strong nmos (level=1 vto=-.1 kp=8.9e6 lambda=0)
.measure strong i(Vs) mag k=2
"""+deck)
            close(mixed['strong']/8.9e6, a*a/4)
            close(phasor(mixed, 'h1')/(-kp), mode(1), 1e-9)


def balanced_junction():
    # Equal junction voltages force equal branch currents at d = ref.
    # The output follows a 1 nV common mode despite a much stronger LO.
    y = run(""".model j d is=1e-14 n=1.05 rs=5 cjo=0.2p tt=0.1n
Vlo lo 0 tone(0 0.8 100Meg 0)
Vref ref 0 tone(0 1n 105Meg 0)
Epos a ref lo 0 0.5
Eneg b ref lo 0 -0.5
D1 b d j
D2 d a j
Rload d ref 50
Cload d ref 50p
.hb freq=100Meg harmonics=5 freq2=105Meg harmonics2=2 rtol=1e-6
.measure lo v(d) mag k=1
.measure rf v(d) real l=1
.measure iflow v(d) mag k=1 l=-1
.measure ifhigh v(d) mag k=1 l=1
.measure diode i(D1) mag k=1
.end
""")
    assert y['diode'] > 50e-6, y
    close(y['rf'], 1e-9, 1e-18)
    for key in ('lo', 'iflow', 'ifhigh'):
        close(y[key], 0., 1e-16)


def junction():
    # At the internal node, equal forward currents imply
    # 2*u^2-u-exp(Vin/Vt)=0 with u=exp(Vmid/Vt).
    y = run("""Vin in 0 tone(.2 .01 1Meg 0)
D1 in mid j
D2 mid 0 k
.model j d (is=1p)
.model k d (is=2p)
.hb freq=1Meg harmonics=8 rtol=1e-7
.measure dc v(mid) real
.measure ac v(mid) real k=1
.end
""")
    vt = 300.15 * 1.380649e-23 / 1.602176634e-19
    cosine = [math.cos(math.tau*i/1024) for i in range(1024)]
    mid = [vt*math.log((1+math.sqrt(1+8*math.exp((.2+.01*c)/vt)))/4) for c in cosine]
    close(y['dc'], math.fsum(mid)/1024, 1e-10)
    close(y['ac'], math.fsum(v*c for v,c in zip(mid,cosine))/512, 1e-10)


def nonlinear():
    # Always in triode. The exact -i(Vd) is beta*Vd*(Vg-Vt-Vd/2).
    y = run("""Vg g 0 tone(.65 .01 101Meg 30)
Vd d 0 tone(.05 .02 100Meg -60)
M1 d g 0 0 n w=10u l=1u
.model n nmos (level=1 kp=1m vto=.4)
.hb freq=100Meg harmonics=2 freq2=101Meg harmonics2=1
.measure dc i(Vd) real
.measure if_real i(Vd) real k=-1 l=1
.measure if_imag i(Vd) imag k=-1 l=1
.measure image i(Vd) imag k=1 l=-1
.measure lo_real i(Vd) real k=1
.measure lo_imag i(Vd) imag k=1
.end
""")
    close(y['dc'], -.01*(.05*.25-.5*(.05**2+.02**2/2)))
    close(phasor(y, 'if'), -1e-6j)
    close(y['image'], 1e-6)
    close(phasor(y, 'lo'), -4e-5*cmath.exp(-1j*math.pi/3))
    small = run("""I1 0 out tone(0 1f 1Meg 0)
D1 out 0 d
.model d d (is=1e-30 n=1)
R1 out 0 1t
.hb freq=1Meg harmonics=2
.measure amp v(out) mag k=1
.end
""")
    close(small['amp'], .001)
    dc, fund, second = diode()
    y = run((HERE / 'diode.cir').read_text())
    close(y['dc'], dc, 1e-9)
    close(phasor(y, 'fund'), fund, 1e-9)
    close(phasor(y, 'second'), second, 1e-9)
    # The undamped linearized prediction overbiases the junction.
    # A half-cycle time shift flips only the odd harmonics.
    strong = (HERE / 'diode.cir').read_text().replace('0.1 10Meg', '10 10Meg')
    forward = run(strong)
    shifted = run(strong.replace('10Meg 20)', '10Meg 200)'))
    close(forward['dc'], shifted['dc'], 1e-8)
    close(phasor(forward, 'fund'), -phasor(shifted, 'fund'), 1e-8)
    close(phasor(forward, 'second'), phasor(shifted, 'second'), 1e-8)
    dc, difference, spur, rf = switch()
    y = run((HERE / 'switch.cir').read_text())
    close(y['dc'], dc, 1e-10)
    close(phasor(y, 'if'), difference, 3e-9)
    close(phasor(y, 'spur'), spur, 5e-11)
    close(y['rf'], abs(rf), 1e-10)
    # Force the opposite axis to require refinement. Both folds of the
    # fine transform must agree with the original phase ordering.
    swapped = (HERE / 'switch.cir').read_text()
    swapped = swapped.replace('freq=100Meg harmonics=7 freq2=101Meg harmonics2=2',
                              'freq=101Meg harmonics=2 freq2=100Meg harmonics2=7')
    swapped = swapped.replace('k=-1 l=1', 'k=1 l=-1').replace('k=3 l=-1', 'k=-1 l=3')
    z = run(swapped.replace('k=0 l=1', 'k=1 l=0'))
    for key in y:
        close(y[key], z[key], 1e-12)
    # Check the same orbit after a load change and compare adjacent periods
    # from a fresh zero-energy transient. A period-two response must fail.
    edited = run((HERE / 'switch.cir').read_text().replace("1k", "820"))
    prev = switch(20000, load=820, cycles=3)
    final = switch(20000, load=820, cycles=4)
    for a, b in zip(prev, final):
        close(a, b, 1e-10)
    close(phasor(edited, 'if'), final[1], 2e-8)
    close(phasor(edited, 'spur'), final[2], 1e-10)


def large_grid():
    # Two always-triode channels share their gate and grounded source.
    # Opposed drains give opposite mixing currents with peak magnitude
    # beta*Vd_ac*Vg_ac/2. The first Jacobian on this deliberately large
    # grid exceeded the derivative budget with full 2-D transforms.
    deck = """Vg g 0 tone(.65 .01 101Meg 30)
Vd d 0 tone(.05 .02 100Meg -60)
Vs s 0 0
Ve e 0 tone(.05 .02 100Meg 120)
M1 d g s 0 n w=10u l=1u
M2 e g s 0 n w=10u l=1u
.model n nmos (level=1 kp=1m vto=.4)
.hb freq=100Meg harmonics=2 freq2=101Meg harmonics2=1 samples=512
.measure if_real i(Vd) real k=-1 l=1
.measure if_imag i(Vd) imag k=-1 l=1
.measure other_real i(Ve) real k=-1 l=1
.measure other_imag i(Ve) imag k=-1 l=1
.measure tail i(Vs) mag k=-1 l=1
.end
"""
    y = run(deck)
    close(phasor(y, 'if'), -1e-6j, 1e-18)
    close(phasor(y, 'other'), 1e-6j, 1e-18)
    close(y['tail'], 0., 1e-18)
    # A 2048 by 2048 grid still exceeds the per-evaluation sample limit.
    run(deck.replace('samples=512', 'samples=2048'), 'E_HB_SIZE')


def recovery():
    # Large diffusion charge. A time shift must rotate the hth harmonic
    # by h times the input phase. Independently recover output voltage
    # from input current by applying KVL through the two linear sections.
    deck = """.model j d is=1e-14 n=1.05 rs=1 cjo=2p tt=50n
Vin in 0 tone(0 2.8 10Meg 0)
Rs in a 50
L1 a b 200n
D1 b 0 j
C1 b out 50p
Rl out 0 50
.hb freq=10Meg harmonics=31 rtol=1e-6
"""
    for h in (1, 5):
        for key, probe in [('v', 'v(out)'), ('i', 'i(Vin)')]:
            for part in ('real', 'imag'):
                deck += f'.measure {key}{h}_{part} {probe} {part} k={h}\n'
    deck += '.end\n'
    y = run(deck)
    shifted = run(deck.replace('10Meg 0)', '10Meg 23)'))
    for h in (1, 5):
        v = phasor(y, f'v{h}')
        i = phasor(y, f'i{h}')
        jw = 1j*math.tau*1e7*h
        node = (2.8 if h == 1 else 0) + i*(50+jw*200e-9)
        close(v, node*50/(50+1/(jw*50e-12)), 1e-10)
        close(phasor(shifted, f'v{h}'), v*cmath.exp(1j*h*math.radians(23)), 1e-9)
    # Settled .tran 20p 1u with .four 10Meg v(out), allowing for truncation.
    close(abs(phasor(y, 'v1')), .26491701, 2e-5)
    close(abs(phasor(y, 'v5')), .16096084, 3e-4)


def amplifier():
    deck = (HERE.parent / 'bipolar/cases/amplifier.cir').read_text()
    ac = run(deck)
    hb = deck.replace('1.04 ac 1', 'tone(1.04 1u 1Meg 0)')
    hb = hb.replace('.ac freq=1Meg', '.hb freq=1Meg harmonics=5')
    y = run(hb.replace(' real\n', ' real k=1\n').replace(' imag\n', ' imag k=1\n'))
    for key in ac:
        close(y[key]*1e6, ac[key], abs(ac[key])*1e-6)


def bipolar_order():
    # With no charge or Early effect, each phase solves one scalar
    # monotone load line. Its base current is (Ic - Is)/bf - Is.
    deck = """Vcc c 0 5
Vin in 0 tone(.35 .37 10Meg 0)
Rb in b 1
Q1 c b 0 q
.model q npn (bf=100 is=1e-15)
.hb freq=10Meg harmonics=1 rtol=1e-7
.measure h1 i(Vcc) mag k=1
.end
"""
    vt = 300.15*1.38064852e-23/1.6021766208e-19
    def reference(r):
        samples = 1024
        def term(k):
            u = math.cos(math.tau*k/samples)
            bias = v = .35+.37*u
            for _ in range(8):
                ic = 1e-15*math.exp(v/vt)
                v = bias-r*((ic-1e-15)/100-1e-15)
            return ic*u
        return 2*math.fsum(map(term, range(samples)))/samples

    # A passive ladder forces port reduction without changing the drive.
    ladder = ''.join(f'R{i} x{i} c 1k\n' for i in range(20))
    for prefix in ('', ladder):
        message = run(prefix+deck, 'E_HB_ORDER')
        assert 'at b capture' in message and 'BJT terminal' in message, message
        close(run(prefix+deck.replace('harmonics=1 ', 'harmonics=15 '))['h1'], reference(1), 1e-11)
        # An ammeter puts the base on an ideal voltage constraint.
        close(run(prefix+deck.replace('Rb in b 1', 'Vb in b 0'))['h1'], reference(0), 1e-14)


def two_tone_order():
    bjt = (HERE / 'bjt_mixer.cir').read_text()
    peak = (HERE / 'peak.cir').read_text()
    # Force port reduction, moving both private node and branch indices.
    ladder = ''.join(f'Rx{i} x{i} 0 1k\n' for i in range(20))
    for prefix in ('', ladder):
        message = run(prefix + bjt, 'E_HB_ORDER')
        assert 'at b capture' in message and 'BJT terminal' in message, message
        message = run(prefix + peak, 'E_HB_ORDER')
        assert 'diode junction' in message, message
        close(float(message.split('capture ')[1].split('%')[0]), 7.90925, .001)

    run(peak.replace('harmonics=1', 'harmonics=3'), 'E_HB_ORDER')
    # Moving 1 ohm from the contact into the feed leaves the load line
    # unchanged and exercises the direct Shockley stamp.
    direct = peak.replace('n2 10', 'n2 11').replace(' rs=1', '')
    message = run(direct, 'E_HB_ORDER')
    assert 'diode terminal' in message, message
    close(float(message.split('capture ')[1].split('%')[0]), 7.90925, .001)
    for deck in (direct, peak):
        fine = deck.replace('harmonics=1', 'harmonics=5').replace('harmonics2=1', 'harmonics2=5')
        close(run(fine)['beat'], .61064473, .002)  # settled 1 ps transient

    # With 1 mV drives the same BJT rectangle is already useful.
    weak = bjt.replace(' 50m ', ' 1m ').replace(' 250m ', ' 1m ')
    close(run(weak)['beat'], run(weak.replace('harmonics2=1', 'harmonics2=3'))['beat'], 1e-8)

    # At imposed voltage the exponential factors over the two phases.
    # Multiply the product by 2 once to convert to a peak phasor.
    held = """V1 a 0 tone(.2 .21 100Meg 0)
V2 b a tone(0 .25 105Meg 0)
D1 b 0 d
.model d d (is=1e-14)
.hb freq=100Meg harmonics=1 freq2=105Meg harmonics2=1 rtol=1e-7
.measure beat i(V1) mag k=-1 l=1
.end
"""
    vt = 300.15*1.380649e-23/1.602176634e-19
    cosines = [math.cos(math.tau*i/128) for i in range(128)]
    def first(a):
        return math.fsum(math.exp(a*c/vt)*c for c in cosines)/128
    expected = 2e-14*math.exp(.2/vt)*first(.21)*first(.25)
    for model in ('', ' rs=0'):
        close(run(held.replace('1e-14)', f'1e-14{model})'))['beat'], expected, 1e-13)
    run(held.replace('1e-14)', '1e-14 rs=1)'), 'E_HB_ORDER')


def ports():
    # Resistor subdivision changes the matrix size without changing the
    # impedance, internal tap, excitation or branch currents. Include a
    # capacitor and current source in the eliminated part of the network.
    def solve(n, method):
        deck = (HERE / 'switch.cir').read_text()
        nodes = ['out']+[f'q{i}' for i in range(1, n+1)]+['0']
        ladder = '\n'.join(f"R{i} {a} {b} {200/n if i<n else 800}"
                           for i, (a, b) in enumerate(zip(nodes, nodes[1:])))
        deck = deck.replace('Vrf in', 'Vrf drive')
        deck = deck.replace('R1 out 0 1k', ladder+f"""
C2 q{n} 0 1p
Irf 0 q{n} tone(0 1u 101Meg -3)
Rdrive drive in 50
.measure iz i(Vrf) imag k=1 l=-1
.measure mid v(q{n}) real k=0 l=1""")
        return run(deck.replace('.hb ', '.hb rtol=.001 '), method=method)

    full = solve(1, 'hb-newton')
    reduced = solve(2048, 'hb-ports')
    for key in full:
        close(reduced[key], full[key], 1e-12)


def port_constraints():
    # The full 8 * 17^2 system exceeds the coupled size limit, even
    # though exactly half its unknowns can be eliminated. Each ideal
    # path from ground to a terminal needs one current kept at DC.
    # Reverse declaration order to swap retained and recovered currents.
    paths = ['Vdd rail 0 2', 'Ld rail d 100n',
             'V1 p 0 tone(.65 .1 100Meg 0)', 'V2 g p tone(0 .05 103Meg 0)']
    # A final zero-volt ammeter can also close the path at two
    # interior nodes. Its current is then the retained unknown.
    split = [paths[0], 'Ld tap d 100n', *paths[2:], 'Vtap rail tap 0']
    body = """
M1 d g 0 0 nch w=1u l=1u
.model nch nmos level=1 kp=.01 vto=.45
.hb freq=100Meg harmonics=8 freq2=103Meg harmonics2=8
.measure dc v(d) real
.measure bias i(Vdd) real
.measure feed i(Ld) real k=1 l=-1
.measure rail i(Vdd) real k=1 l=-1
.measure beat_real v(d) real k=1 l=-1
.measure beat_imag v(d) imag k=1 l=-1
.end
"""
    for order in (paths, reversed(paths), split):
        y = run('\n'.join(order) + body, method='hb-ports')
        # Saturated Id = .005 * (.2 + .1 cos(a) + .05 cos(b))^2.
        # At signed frequency -3 MHz the drain sees -jwL times Id.
        close(y['dc'], 2)
        close(y['bias'], -.005*(.2**2+(.1**2+.05**2)/2))
        close(y['feed'], 25e-6)
        close(y['rail'], -25e-6)
        close(phasor(y, 'beat'), 1j*math.tau*3e6*100e-9*25e-6)
    deck = '\n'.join(paths) + body
    run('Vshort d 0 2\n' + deck, 'E_SINGULAR')
    # Four retained unknowns at 23^2 fit, but 25^2 exceed the limit.
    y = run(deck.replace('=8', '=11'), method='hb-ports', probe='E_HB_SIZE')
    close(phasor(y, 'beat'), 1j*math.tau*3e6*100e-9*25e-6)
    run(deck.replace('=8', '=12'), 'E_HB_SIZE')


def physics():
    deck = (HERE / 'physics.cir').read_text()
    # A drain shunt has no AC current under the ideal DC clamp. Place
    # its internal nodes ahead of every device to move all retained pins.
    ladder = 'R0 x0 0 1k\n' + ''.join(f'R{i} x{i} x{i-1} 1k\n' for i in range(1, 18))
    ladder += 'R18 d x17 1k\n'
    omega = math.tau*1e3
    k = 1.380649e-23/1.602176634e-19

    # At prescribed I and V the flux and channel current are explicit.
    # Integrate each cosine coefficient on a separate phase grid.
    def cosine(f, h):
        n = 1024
        return 2/n * math.fsum(f(math.cos(math.tau*i/n)) * math.cos(h*math.tau*i/n)
                               for i in range(n))

    def flux(c):
        return 1e-5 * math.tanh(2*c)

    def channel(c):
        vt = k*300.15
        def square(v):
            return math.log1p(math.exp((.1+.1*c-v)/(2*vt)))**2
        return 2*200e-6*vt**2 * (square(0) - square(1))

    # Linearize the heat equation at the independently solved bias.
    # I=Is expm1(V/kT), so dI/dT = -(V/T) dI/dV at eg=xti=0.
    temp = 300.15
    for _ in range(6):
        bias = 1e-5 * math.expm1(.1/(k*temp))
        temp = 300.15 + 100*bias
    g = (bias+1e-5)/(k*temp)
    gt = -.1*g/temp
    rise = (bias+.1*g)*1e-6/(.001 + 1j*omega*160e-9 - .1*gt)
    source = -(g*1e-6 + gt*rise)
    for prefix, method in [('', 'hb-newton'), (ladder, 'hb-ports')]:
        y = run(prefix + deck, method=method)
        close(y['r1'], .008)
        close(y['i1'], .002)
        for h in [1, 3]:
            close(y[f'x{h}'], h*omega*cosine(flux, h))
        close(y['fet'], -cosine(channel, 1), 1e-15)
        close(y['rise'], temp-300.15, 1e-10)
        close(y['bias'], -bias, 1e-12)
        close(phasor(y, 't'), rise, 1e-14)
        close(phasor(y, 'amp'), source, 1e-16)

    run('C1 a 0 c0=1p c1=2p t1=1u\nR1 a 0 1k\n.hb freq=1k harmonics=1\n'
        '.measure v v(a) real\n', 'E_ANALYSIS')


if __name__ == '__main__':
    physics()
    resonance()
    tiny_drop()
    mixing()
    behavioral()
    coherent_drives()
    coherent_null()
    cutoff()
    regions.check(run, phasor, close)
    order.check(run, phasor, close)
    lines.check(run, phasor, close)
    current_scale()
    balanced_junction()
    junction()
    nonlinear()
    large_grid()
    recovery()
    amplifier()
    bipolar_order()
    two_tone_order()
    ports()
    port_constraints()
