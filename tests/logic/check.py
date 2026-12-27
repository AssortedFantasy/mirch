"""Run from the repository root with python3 tests/logic/check.py [executable]."""
import json
import math
import subprocess
import sys

EXE = sys.argv[1] if len(sys.argv) > 1 else 'out/mirch'


def run(deck, mode='--logic', *, local=True):
    process = subprocess.run([EXE, mode, '-'], input=deck, text=True, capture_output=True)
    data = json.loads(process.stdout)
    assert data.get('solve') == 'ok', (data, deck)
    if mode == '--logic':
        assert (data['stats']['method'] == 'logic-radau') == local, (data, deck)
    return data


def near(value, expected, budget, name):
    assert abs(value - expected) <= budget, (name, value, expected, budget)


def compare(deck):
    # The independent generic MNA solve uses a much finer grid.
    coarse = run(deck)
    fine = run(deck.replace('maxstep=1n rtol=.001 atol=1e-5',
                            'maxstep=.2p rtol=1e-6 atol=1e-9'), '--generic')
    for k, v in coarse['results'].items():
        ref = fine['results'][k]
        assert v['status'] == ref['status'], (k, v, ref)
        if 'value' in ref:
            near(v['value'], ref['value'], {'C': 1e-17, 'V': .0002, 's': .03e-12}[v['unit']], k)
    return coarse


NAND = """Vd 0 vdd -1.8
Va a 0 pulse(0 1.8 40p 40p 30p 120p 300p)
Vb b 0 pwl(0 1.8 110p 1.8 160p 0 270p 0 350p 1.8)
.model n nmos (level=1 kp=200u vto=.45 lambda=.04 gamma=.52 phi=.6)
.model p pmos (level=1 kp=100u vto=-.5 lambda=.025 gamma=.1)
Mna mid a x 0 n w=2u l=.18u
Mnb mid b 0 0 n w=2u l=.18u
Mpa vdd a x vdd p w=1.7u l=.18u
Mpb x b vdd vdd p w=1.7u l=.18u
Cmid mid 0 5f
Cx 0 x 10f ic=-1.8
Cxm x mid .2f ic=1.8
Mn2 y x 0 0 n w=1u l=.18u
Mp2 y x vdd vdd p w=1.7u l=.18u
Cy y 0 10f
.tran to=650p init=given maxstep=1n rtol=.001 atol=1e-5
.measure xlow v(x) min from=70p to=180p
.measure midpeak v(mid) max
.measure xfall v(x) fall=2 level=.9
.measure yhigh v(y) max from=50p to=150p
.measure yrise v(y) rise=2 level=.9
.measure ysample v(y) at=100p
.measure q i(Vd) integral from=57p to=604p
.measure noa v(a) rise=3 level=.9
.end
"""
nand = compare(NAND)['results']
assert nand['noa']['status'] == 'no_crossing_in_window'
assert nand['yrise']['value'] > nand['xfall']['value']
assert nand['q']['value'] > 0
# Shorted body and source partials in a capacitively connected group.
compare(NAND.replace('mid a x 0 n', 'mid a x mid n')
        .replace('Cy y 0 10f', 'Cy y 0 10f\nCxy x y .1f ic=1.8'))
# Feedback between separate channel groups and unsupported probes fall back.
for extra in ('Mfeed x y vdd vdd p', '.measure i i(Vd) at=500p'):
    run(NAND.replace('.end', extra + '\n.end'), local=False)


def parallel(c):
    return run(f"""Vd vdd 0 1.8
Vi in 0 pulse(0 1.8 1n 100p 100p 1n 3n)
.model n nmos (level=1 kp=200u vto=.45)
.model p pmos (level=1 kp=100u vto=-.5)
Mn1 a in 0 0 n
Mp1 a in vdd vdd p
Ca a 0 10f
Mn2 b in 0 0 n
Mp2 b in vdd vdd p
Cb b 0 {c}
.tran to=3n maxstep=1n rtol=.001 atol=1e-5
.measure ta v(a) fall=1 level=.9
.measure tb v(b) fall=1 level=.9
.measure q i(Vd) integral
.end
""")


same, edit = parallel('10f'), parallel('10.1f')
assert same['results']['ta'] == same['results']['tb']
assert edit['results']['ta']['value'] < edit['results']['tb']['value']
assert same['stats']['steps'] < edit['stats']['steps']

# A constant balanced current must survive an analytical stationary interval.
dc = run("""Vd vdd 0 2
R1 vdd a 1k
R2 a 0 1k
C1 a 0 1p ic=1
.tran to=1 init=given maxstep=1p maxsteps=10
.measure q i(Vd) integral from=.2 to=.7
.measure v v(a) at=.65
.end
""")
near(dc['results']['q']['value'], -.0005, 1e-18, 'dc charge')
assert dc['results']['v']['value'] == 1

# Voltage changes smaller than a Newton tolerance per step must accumulate.
drift = run("""Vd vdd 0 1
R1 vdd a 1g
C1 a 0 1n
.tran to=10u init=given maxstep=1n rtol=.01
.measure x v(a) at=10u
.end
""")
near(drift['results']['x']['value'], -math.expm1(-10e-6), 1e-15, 'drift')

# The analytical tail must preserve a switching charge despite a billion
# time constants. Skipping just because a node starts on a rail would fail.
tail = run("""Vd vdd 0 1
R1 vdd x 1k
C1 x 0 1p
.tran to=1 init=given maxstep=10p maxsteps=10000
.measure half v(x) rise=1 level=.5
.measure q i(Vd) integral
.measure final v(x) at=1
.end
""")
near(tail['results']['half']['value'], 1e-9 * math.log(2), 1e-16, 'tail half')
near(tail['results']['q']['value'], -1e-12, 1e-24, 'tail charge')
near(tail['results']['final']['value'], 1, 1e-13, 'tail voltage')

# Unrelated charge observations cannot influence the accepted voltage arcs.
plain = run(NAND.replace('.measure q i(Vd) integral from=57p to=604p\n', ''))
split = run(NAND.replace('.end', '''.measure q1 i(Vd) integral from=57p to=116.37p
.measure q2 i(Vd) integral from=116.37p to=604p
.measure q3 i(Vd) integral from=301.29p to=301.29p
.end'''))
for key, v in plain['results'].items():
    assert v == split['results'][key], (key, v, split['results'][key])
assert plain['stats']['steps'] == split['stats']['steps']
charge = split['results']
near(charge['q']['value'], charge['q1']['value'] + charge['q2']['value'], 1e-27, 'split')
assert charge['q3']['value'] == 0

# A passive voltage cannot reach an asymptotic rail from the interior
# in finite time. Deliberately permit large steps during the tail.
asymptote = run("""Vd vdd 0 1
R1 vdd x 1k
C1 x 0 1p
.tran to=1u init=given rtol=.01
.measure rail v(x) rise=1 level=1
.measure close v(x) rise=1 level=.999999999999999
.end
""")
assert asymptote['results']['rail']['status'] == 'no_crossing_in_window'
assert asymptote['results']['close']['status'] == 'uncertain_crossing'

# 10,000 sub-ulp voltage increments must agree with integrated charge.
for h in (1e-17, 1.2e-16, 1.1e-15):
    end = h*10000
    tiny = run(f"""Vd vdd 0 2
R1 vdd x 1g
Cx x 0 1n ic=1
.tran to={end} init=given maxstep={h} rtol=.001
.measure sample v(x) at={end}
.measure q i(Vd) integral
.end
""")['results']
    near(tiny['sample']['value'], 1 - math.expm1(-end), math.ulp(1.), 'sub-ulp drift')
    near((tiny['sample']['value']-1)*1e-9, -tiny['q']['value'], 2e-25, 'charge balance')

# An overflowing body correction must not quietly classify a channel as
# cut off. Preserve the ordinary model diagnostic on fallback.
invalid = """Vd vdd 0 1.8
Vg gate 0 0
.model n nmos (level=1 kp=200u vto=.4 gamma=1.5e308)
Mx out gate vdd 0 n
C1 out 0 10f ic=1.8
.tran to=1p init=given
.measure s v(out) at=1p
.end
"""
p = subprocess.run([EXE, '--logic', '-'], input=invalid, text=True, capture_output=True)
assert json.loads(p.stdout)['error']['code'] == 'E_DEVICE', p.stdout
