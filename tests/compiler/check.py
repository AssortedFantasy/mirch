"""Exercise the explicit device laws through the public deck and script interfaces."""

import json
import math
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

MIRCH = Path(sys.argv[1] if len(sys.argv) > 1 else 'out/mirch').resolve()
CASES = Path(__file__).resolve().parents[2] / 'examples' / 'physics'
KB_Q = 1.380649e-23 / 1.602176634e-19


def run(*args, stdin=None, error=None):
    cmd = [MIRCH, *args]
    p = subprocess.run(cmd, cwd=CASES, input=stdin, capture_output=True, text=True, timeout=15)
    if (p.returncode != 0) != bool(error):
        raise AssertionError((cmd, p.returncode, p.stderr, p.stdout[:300]))
    if '--batch' in args:
        return [json.loads(line) for line in p.stdout.splitlines()]
    result = json.loads(p.stdout)
    assert result.get('error', {}).get('code') == error, result
    return result


def inspect(name):
    data = run('--inspect', CASES / (name + '.cir'))
    return {d['name']: d for d in data['devices']}


def close(actual, expected):
    assert math.isclose(actual, expected, rel_tol=1e-10, abs_tol=1e-22), (actual, expected)


def storage():
    coil = inspect('coil')['L1']
    assert coil['law'] == 'sat_inductor' and coil['rser'] == 1
    close(coil['l0'], 1e-5)
    close(coil['isat'], .01)
    ac = run(CASES / 'coil.cir')['results']
    close(ac['resistance']['value'], 1)
    close(ac['reactance']['value'], 10 / math.cosh(1)**2)

    cap = inspect('motion')['C1']
    assert cap['law'] == 'moving_cap' and cap['ic'] == 0
    for name, value in dict(c0=1e-12, c1=2e-12, t0=0, t1=1e-6).items():
        close(cap[name], value)
    # Check that a field change and then its removal both reach the compiled law.
    batch = "a motion.cir\nb - C1.c1=3p\nc - C1.c1=1p\nd -\n"
    rows = run('--batch', '--reuse', stdin=batch)
    assert [row['case'] for row in rows] == list('abcd'), rows
    for row, delta in zip(rows, [1, 2, 0, 1]):
        assert row['status'] == 'ok', row
        close(row['results']['source_current']['value'], -delta * 1e-6)
        close(row['results']['supplied_negative']['value'], -delta * 1e-12)


def voltage_cap():
    # Strong coefficients distinguish dQ/dV, Q/V and a frozen zero-bias C.
    cap = "Cprobe p 0 c0=1p vc1=-.25 vc2=.5"
    ac = f"""Vdrive p 0 2 ac 1
{cap}
.ac freq=1Meg
.measure cap i(Vdrive) imag
"""
    close(run('-', stdin=ac)['results']['cap']['value'], -2 * math.pi * 1e6 * 2.5e-12)
    bias = run('bias', '-', '--json', stdin=ac)['devices']['Cprobe']
    for pin, sign in [('p', 1), ('n', -1)]:
        close(bias['terminals'][pin]['q'], sign * (2 - .5 + 8/6)*1e-12)
    for start, ic in [('op', ''), ('given', ' ic=-1')]:
        deck = f"""Vdrive p 0 pwl(0 -1 1u 2 2u 2)
{cap}{ic}
.tran to=2u maxstep=2n init={start}
.measure start i(Vdrive) at=0
.measure mid i(Vdrive) at=.5u
.measure end i(Vdrive) at=1.5u
.measure q i(Vdrive) integral
"""
        row = run('--stage-charge', '-', stdin=deck)['results']
        close(row['start']['value'], 0 if start == 'op' else -5.25e-6)
        close(row['mid']['value'], -3e-6)
        close(row['end']['value'], 0)
        close(row['q']['value'], -4.125e-12)
    run('-', 'Cprobe.vc1=2', stdin=ac, error='E_RANGE')
    run('-', stdin=ac.replace('vc2=.5', 'vc2=-.5'), error='E_RANGE')


def constitutive():
    # Distinguish Q/V, dQ/dV and integral V dQ. Drive the dual winding
    # by a current ramp so its voltage is the incremental slope times dI/dt.
    for method in ('sdirk2', 'bdf', 'trap'):
        result = run('storage.cir', 'tran.method='+method)['results']
        expected = dict(amps=.00175, volts=.35, charge=2e-9, electric=1.25e-9,
                        flux=4e-7, magnetic=25e-9, discharge=-4e-9, net=0)
        for key, want in expected.items():
            actual = result[key]['value']
            assert math.isclose(actual, want, rel_tol=1e-6, abs_tol=1e-20), (method,key,actual)
    # The local parameter must bind per instance, including after reuse.
    ac = """.param scale=1n
.subckt dielectric p coefficient=2n
C1 p 0 q={coefficient * (x + x*x*x)}
.ends
X1 p dielectric coefficient={scale}
X2 p dielectric
Vdrive p 0 1 ac 1
Idrive 0 a .1 ac 1
L1 a 0 FLUX={2u*(x+100*x**3)}
.ac freq=1Meg
.measure iq i(Vdrive) imag
.measure vphi v(a) imag
"""
    with TemporaryDirectory() as tmp:
        p = Path(tmp)/'test.cir'
        p.write_text(ac)
        rows = run('--batch', '--reuse', stdin=f"a {p}\nb - scale=3n\nc -\n")
        for row, cp in zip(rows,[1e-9,3e-9,1e-9],strict=True):
            close(row['results']['iq']['value'], -2*math.pi*1e6*4*(cp+2e-9))
            close(row['results']['vphi']['value'], 2*math.pi*1e6*8e-6)
        result = run('sensitivity',p,'--wrt','scale','--json')['results']
        close(result['iq']['derivatives']['scale'], -2*math.pi*1e6*4)
    # Integrate a step in differential capacitance. Direct exp(1000)
    # overflows. Check both tails and the slope at the knee.
    for v, slope in [(-1, 1), (0, 2), (1, 3)]:
        knee = f"""Vtest p 0 {v} ac 1
Cstep p 0 Q={{1p*(x+0.002*softplus(1000*x))}}
.ac freq=1Meg
.measure iq i(Vtest) imag
"""
        close(run('-', stdin=knee)['results']['iq']['value'], -math.tau*1e6*1e-12*slope)
        point = run('bias', '-', '--json', stdin=knee)['devices']['Cstep']
        close(point['terminals']['p']['q'], 1e-12*{-1:-1, 0:0.002*math.log(2), 1:3}[v])
    # Absolute storage is a user convention. Retain it in bias readout.
    # A constant *inside* a nonlinear expression affects the slope too.
    bias = """Vdrive p 0 1
Cstore p 0 Q={1n*(x+(x+2)^3+5)}
Idrive a 0 .1
Lstore a 0 Flux={2u*(x+x*x*x-4)}
.op
"""
    points = run('bias','-','--json',stdin=bias)['devices']
    close(points['Cstore']['terminals']['p']['q'], 33e-9)
    close(points['Cstore']['terminals']['n']['q'], -33e-9)
    close(points['Cstore']['c'], 28e-9)
    close(points['Lstore']['flux'], -8.202e-6)
    close(points['Lstore']['l'], 2.06e-6)
    # Supply offset cancels from the .ic voltages and the displacement.
    high = """Vref lo 0 400
Icharge lo p pwl(0 0 .1u 1m)
Cstore p lo Q={1n*(x+0.1*tanh(x))} ic=.2
Rload a lo 1
Lstore a lo Flux={1u*x} ic=1
.tran to=1u maxstep=5n init=given rtol=1e-6 atol=1e-8
.measure final v(p,lo) at=1u
.measure flux i(Lstore) at=1u
.measure received i(Cstore) integral
"""
    # Give charge and flux enormous fixed offsets. Subtraction of
    # absolute stored quantities in binary64 would lose entire steps.
    shifted = high.replace('x+0.1','1e15+x+0.1').replace('1u*x','1u*(x-1e15)')
    for method in ('sdirk2', 'bdf', 'trap'):
        row = run('-', 'tran.method='+method, stdin=high)['results']
        shifted_row = run('-', 'tran.method='+method, stdin=shifted)['results']
        for key in row:
            close(row[key]['value'], shifted_row[key]['value'])
        x = row['final']['value']
        assert abs(x-.2 + .1*(math.tanh(x)-math.tanh(.2)) - .95) < 3e-6, row
        assert abs(row['flux']['value']-math.exp(-1)) < 3e-6, row
        assert abs(row['received']['value']-9.5e-10) < 3e-15, row
    # A changing reference cannot be removed by DC recentering. The
    # 1 mA pulse places 150 pC on the plate whatever drives the return.
    for ref in ('pwl(0 0 .2u 400)', 'sin(400 1 1Meg)'):
        pulse = f"""Vref lo 0 {ref}
Icharge lo p pwl(0 0 .1u 1m)
Cstore p lo Q={{1n*(.2*x+.8*tanh(x))}}
.tran to=.2u maxstep=5n maxsteps=2000 init=given rtol=1e-6 atol=1e-8
.measure final v(p,lo) at=.2u
"""
        for method in ('bdf', 'trap'):
            x = run('-', 'tran.method='+method, stdin=pulse)['results']['final']['value']
            assert abs(.2*x+.8*math.tanh(x)-.15) < 3e-7, (method, ref, x)
    # A separate clock and moving dielectric require evaluation at
    # stage time. The floating capacitor still needs a sub-ulp voltage
    # increment. Dropping explicit dC/dt would lose the other plate's 1 pC.
    coupled = """Vcm lo 0 pwl(0 400 .2u 401)
Icharge lo x pwl(0 0 .1u 1m)
Cstore x lo Q={1n*x}
Bclock clk 0 V={time}
Vsteady y 0 1
Cmotion y 0 c0=1p c1=2p t0=0 t1=.2u ic=1
.tran to=.2u maxstep=5n maxsteps=2500 init=given rtol=1e-6 atol=1e-8
.measure final v(x,lo) at=.2u
.measure clock v(clk) at=.2u
.measure motion i(Vsteady) integral
"""
    for method in ('bdf', 'trap', 'sdirk2'):
        row = run('-', 'tran.method='+method, stdin=coupled)['results']
        assert abs(row['final']['value']-.15) < 3e-7, (method,row)
        close(row['clock']['value'], 2e-7)
        close(row['motion']['value'], -1e-12)
    # A clock in the algebraic part of an integral sensor leaves
    # Q autonomous. The voltage rises quadratically from 0 to .05 V,
    # then linearly from .05 to .15 V, giving 11 2/3 nV s.
    sensor = """Vcm lo 0 pwl(0 400 .2u 401)
Icharge lo x pwl(0 0 .1u 1m)
Cstore x lo Q={1n*x}
Bclock clk 0 V={1e6*(time+idt(v(x,lo)))}
.tran to=.2u maxstep=5n maxsteps=2500 init=given rtol=1e-6 atol=1e-8
.measure clock v(clk) at=.2u
"""
    for method in ('bdf', 'trap', 'sdirk2'):
        row = run('-', 'tran.method='+method, stdin=sensor)['results']
        assert abs(row['clock']['value']-(.2+.1*(.05/3+.1))) < 3e-7, (method,row)
    for bad in ['-x', 'x+time', 'x+v(a)', '1n', 'if(x>0,x,2*x)', 'x+sqrt(-1)']:
        run('-',stdin=f"V1 p 0 1\nC1 p 0 Q={{{bad}}}\n.op\n.measure out v(p)\n",error='E_STORAGE')
    run('-',stdin=high.replace('init=given','init=op'),error='E_IC')


def resonator():
    # Independent phase and work check with neither state prescribed.
    # In units of V and sqrt(C0/L0) A the two stored energies are
    # E(s) = s²/2 + 3s⁴/4 nJ. Along the orbit E(v)+E(i) = 5/4.
    # Solve that quadratic in i², then integrate dt = -Q'(v) dv / i.
    # Substitute v=sin(theta) to remove the endpoint singularity.
    def quarter_time(n):
        total = 0.
        for k in range(n):
            u = math.sin((k+.5)*math.pi/(2*n))**2
            total += (1+3*u)*math.sqrt((1+math.sqrt(16-6*u-9*u*u))/(5+3*u))
        return math.sqrt(1e-15)*math.pi/(2*n)*total

    transfer = quarter_time(64)
    close(transfer, quarter_time(128))
    half = math.sqrt((math.sqrt(8.5)-1)/3)  # E(v) = E(i) by time reversal
    amps = math.sqrt(1e-3)
    expected = dict(transfer=transfer, half_v=half, half_i=amps*half, peak=amps,
                    electric=-1.25e-9, magnetic=1.25e-9)
    for method in ('sdirk2', 'bdf', 'trap'):
        result = run('resonator.cir', 'tran.method='+method)['results']
        for key, want in expected.items():
            actual = result[key]['value']
            assert math.isclose(actual, want, rel_tol=3e-6), (method,key,actual,want)


def clipped_charge():
    # A ramp into fixed and voltage-dependent capacitors. The integrated
    # source current is the negative change in charge, also inside a step.
    def q(v):
        return 4e-12 * v + 2e-12 * (v - .125 * v**2 + v**3 / 6)

    for method in ["bdf", "trap"]:
        deck = f"""Vdrive p 0 pwl(0 0 1u 2 2u 2)
Cfixed p 0 3p
Ceq p 0 c0=1p c1=1p t0=0 t1=1u
Cpoly p 0 c0=2p vc1=-.25 vc2=.5
.tran method={method} to=2u maxstep=13n rtol=1e-6
.measure full i(Vdrive) integral
.measure middle i(Vdrive) integral from=123.456n to=815.321n
"""
        row = run('-', stdin=deck)
        assert row['stats']['method'] == method
        close(row['results']['full']['value'], -q(2))
        close(row['results']['middle']['value'], q(2*.123456) - q(2*.815321))


def thermal():
    path = CASES / 'thermal.cir'
    hot = inspect('thermal')['Dhot']
    assert hot['law'] == 'thermal_diode' and hot['internal_nodes'] == ['@Dhot[dt]']
    assert hot['rth'] == 250 and hot['cth'] == 1e-6
    op = run(path)['results']
    v = op['drop']['value']
    assert op['rise']['unit'] == 'K'
    close(op['rise']['value'], .05 * 250 * v)
    t = 300.15 + .05 * 250 * v
    saturation = 1e-14 * (t/300.15)**3 * math.exp(1.11/KB_Q * (1/300.15 - 1/t))
    close(v, KB_Q * t * math.log1p(.05 / saturation))
    run('-', stdin=path.read_text().replace('.end', '.measure mixed v(d,@Dhot[dt])'),
        error='E_PROBE')
    run('--tolerance', '.1', path, '--observe', 'drop', error='E_TOLERANCE')


def channel():
    models = inspect('inverter')
    for name, sign in [('Mp', -1), ('Mn', 1)]:
        d = models[name]
        assert d['law'] == 'ekv_mos' and d['sign'] == sign and d['vto'] == sign * .4
    inv = run(CASES / 'inverter.cir')
    assert inv['status'] == 'ok' and 1e-10 < inv['results']['fall']['value'] < 1e-9, inv
    ac = """Vbias d 0 1 ac 1
M1 d d 0 0 n w=2u l=1u
.model n ekvn gamma=0
.ac freq=1
.measure test i(Vbias) mag
"""
    run('--noise', '--input', 'Vbias', '-', stdin=ac, error='E_NOISE_MODEL')
    run('-', stdin=ac.replace('ekvn', 'nmos level=2'), error='E_MODEL')
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / 'probe.mi'
        path.with_name('cards.cir').write_text('.model n ekvn gamma=0 vto=.4 kp=100u\n')
        path.write_text("""models process from "cards.cir"
param width = 2um
net rail
drive = V(rail, 0, 1V)
dut = MOS(d=rail, g=rail, s=0, b=0, model=process.n, w=width, l=1um)
experiment one {
    point = op()
    current = point.i(drive.p)
}
""")
        data = run('sensitivity', path, '--experiment', 'one', '--json', '--wrt', 'width')
    result = data['results']['current']
    # With the mobility corrections and body factor zero the tied-rail
    # current is a single difference of squared softplus terms, linear in W.
    ut = KB_Q * 300.15
    qf = math.log1p(math.exp(.6 / (2*ut)))
    qr = math.log1p(math.exp(-.4 / (2*ut)))
    current = -2 * 100e-6 * 2 * ut**2 * (qf**2 - qr**2)
    close(result['value'], current)
    close(result['derivatives']['width'], current / 2e-6)


storage()
voltage_cap()
constitutive()
resonator()
clipped_charge()
thermal()
channel()
