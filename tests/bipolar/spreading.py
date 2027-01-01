"""Independent terminal checks for distributed base resistance."""
import json
import math
import subprocess


def run(exe, deck, *args, error=None):
    p = subprocess.run([exe, *args, '-'], input=deck, capture_output=True, text=True, timeout=15)
    if error:
        assert p.returncode and error in p.stderr, (p.stderr, deck)
        return
    assert p.returncode == 0, (p.stderr, deck)
    return json.loads(p.stdout)


def close(x, y, tol=2e-9):
    assert math.isclose(x, y, rel_tol=tol, abs_tol=abs(y)*tol), (x, y)


def check(exe):
    # Short C and E. With BF=BR=2 the intrinsic base current is the
    # Shockley current. Current drive fixes Vbe independently of RB.
    vt = 300.15*1.38064852e-23/1.6021766208e-19
    for law in ('irb=.5m', 'ikf=1m ikr=1m nkf=.63 vaf=30 var=50'):
        def voltage(i):
            v = vt*math.log1p(i/2e-15)
            if law.startswith('irb'):
                u = i/.0005
                a = (math.sqrt(1+14.59025*u)-1)/2.4317/math.sqrt(u)
                fraction = 3*(math.tan(a)-a)/a/math.tan(a)**2
            else:
                fraction = 2*(1-v/30-v/50)/(1+(1+8*i/.001)**.63)
            resistance = 20 + 130*fraction
            return v+i*resistance, resistance

        for sign, area, current in ((1,2,.0005), (-1,1,.003), (1,.5,1e-8)):
            kind = 'npn' if sign > 0 else 'pnp'
            deck = f"""Iin 0 b {sign*area*current} ac 1
Q1 0 b 0 device area={area}
.model device {kind} rb=150 rbm=20 {law} bf=2 br=2 is=2e-15
.ac freq=1Meg
.measure input v(b) mag
"""
            expected, resistance = voltage(current)
            bias = run(exe, deck, 'bias', '--json')['devices']['Q1']
            base = bias['terminals']['b']
            assert base['node'] == 'b'
            close(base['v'], sign*expected)
            close(base['i'], sign*area*current, 1e-7)
            # dV/dI includes the change of the base resistance with bias.
            h = current*1e-4
            slope = (voltage(current+h)[0]-voltage(current-h)[0])/(2*h*area)
            for flags in ((), ('--generic',)):
                ac = run(exe, deck, *flags)['results']['input']['value']
                close(ac,slope,2e-7)
            if current == .0005:
                # At fixed internal current the thermal voltage drop is
                # that of the bias resistance, not the differential slope.
                noise = run(exe,deck,'noise','--input','Iin','--contributors')
                idx = noise['sources'].index('r(Q1.b)')
                value = noise['results']['input']['points'][0]['source_output_psd'][idx]
                close(value,4*1.380649e-23*300.15*resistance/area)
                bath = run(exe,deck,'noise','--input','Iin','--contributors','--kelvin','100')
                close(bath['results']['input']['points'][0]['source_output_psd'][idx],
                      4*1.380649e-23*100*resistance/area)
                muted = run(exe,deck,'noise','--input','Iin','--contributors','--mute-noise','r(Q1.b)')
                assert 'r(Q1.b)' not in muted['sources']

        # A changing series input resistor moves the DC bias as well as
        # the 10 MHz transfer. Check the second derivatives of both laws.
        def amplifier(r):
            return f"""Vcc cc 0 2
Vb drive 0 .88 ac 1
Rs drive b {r}
Rl cc c 250
Q1 c b 0 np
.model np npn is=1e-16 rb=140 rbm=5 {law} rc=10 re=2 cje=2p cjc=.2p
.ac freq=10Meg
.measure gain v(c) mag
"""
        result = run(exe,amplifier(30),'sensitivity','--wrt','Rs.r','--json')
        adj = result['results']['gain']['derivatives']['Rs.r']
        gains = [run(exe,amplifier(r))['results']['gain']['value'] for r in (29.999,30.001)]
        close(adj,(gains[1]-gains[0])/.002,2e-6)

    # At -40 C a shunt on both sides of the contact can put the
    # temporary equations at a fold. Only test the physical solution.
    cold = """Iin 0 b 1.25m
Q1 0 b 0 q area=.25
.model q npn is=7f br=4 rb=800 rbm=35 irb=4u
.temp -40
.op
.measure vb v(b)
"""
    vt = 233.15*1.38064852e-23/1.6021766208e-19
    sat = 7e-15*(233.15/300.15)**3*math.exp(-67*1.11/300.15/vt)
    current = .005
    u = current/4e-6
    a = (math.sqrt(1+14.59025*u)-1)/2.4317/math.sqrt(u)
    rb = 35+765*3*(math.tan(a)-a)/a/math.tan(a)**2
    vb = vt*math.log1p(current/(.26*sat))+current*rb
    close(run(exe,cold)['results']['vb']['value'],vb)
    # The unrelated divider forces high-precision DC drops. All four
    # contact voltages must use the same reference during refinement.
    guard = "V1 in 0 1\nR1 in out 1u\nR2 out 0 1k\n.measure drop v(in,out)\n"
    mixed = run(exe,guard+cold)['results']
    close(mixed['vb']['value'],vb)
    close(mixed['drop']['value'],1e-6/(1e-6+1e3))

    # Translating the source and both junctions cannot change Vbe.
    # The net base injection reaches the contact via a voltage source.
    for sign in (1,-1):
        weak = f"""Vref rail 0 {30*sign}
Iin rail force {sign*1e-11}
Vsense force b 0
Q1 rail b rail rail q area=.1
.model q {'npn' if sign > 0 else 'pnp'} is=7f br=4 rb=800 rbm=35 irb=4u
.temp -40
.op
.measure vb v(b,rail)
"""
        expected = vt*math.log1p(1e-10/(.26*sat))+1e-10*800
        close(run(exe,weak)['results']['vb']['value'],sign*expected)

    # An inactive junction with a tiny emission coefficient cannot
    # poison the active law even when its exponential overflows.
    deck = """Iin 0 b 100u ac 1
Q1 0 b 0 cell area=3
.model cell npn is=7f br=4 rb=100 rbm=3 irb=1u
.ac freq=1
.measure input v(b) mag
"""
    base = run(exe,deck)['results']['input']['value']
    for leak in ('ne=.02 ise=0', 'nc=.01 isc=0'):
        disabled = deck.replace('irb=1u','irb=1u '+leak)
        close(run(exe,disabled)['results']['input']['value'],base)
    for value in ('','rbm=100'):
        fixed = deck.replace('rbm=3 irb=1u',value)
        noise = run(exe,fixed,'noise','--input','Iin','--contributors','--kelvin','100')
        idx = noise['sources'].index('r(Q1.b)')
        close(noise['results']['input']['points'][0]['source_output_psd'][idx],
              4*1.380649e-23*100*100/3)

    for bad,error in [('rb=2 rbm=3','E_RANGE'),('rb=2 irb=-1','E_RANGE'),('rb=2 rbm=1 ptf=2','E_MODEL')]:
        run(exe, f'Q1 0 0 0 q\n.model q npn {bad}\n.op\n.measure v v(0)\n', error=error)
