"""Analytic and independently re-stepped checks of DC and SDIRK2 sensitivities."""
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile


HERE = Path(__file__).resolve().parent
MIRCH = Path(sys.argv[1] if len(sys.argv)>1 else 'out/mirch').resolve()
ADJOINT = Path(sys.argv[2] if len(sys.argv)>2 else 'out/sensitivity').resolve()


def call(exe, path, *args, code=0):
    cmd = [exe, *(['--generic'] if exe == MIRCH else []), path, *args]
    p = subprocess.run(cmd, capture_output=True, text=True, timeout=30)
    if p.returncode != code:
        sys.exit(f'{cmd} exited {p.returncode} instead of {code}: {p.stderr[:400]}')
    return json.loads(p.stdout)


def close(name, actual, target, tol):
    if not abs(actual-target) <= tol:
        sys.exit(f'{name} = {actual!r}, expected {target!r} +/- {tol:.3g}. Replay {sys.argv}')


def compare(path, atol, reltol=.002):
    record = call(ADJOINT, path)
    for name, value in record['parameters'].items():
        eps = .0002
        minus, plus = [call(MIRCH, path, f'{name}={value*(1+s*eps):.17g}')['results']
                       for s in (-1, 1)]
        for key, item in record['results'].items():
            # Compare dimensioned response to a fractional parameter change.
            ref = (plus[key]['value']-minus[key]['value'])/(2*eps)
            actual = value*item['derivatives'][name]
            close(f'{path.name}/{key}/{name}', actual, ref, atol[key] + reltol*abs(ref))


def main():
    rc = HERE / 'buffered.cir'
    point = call(ADJOINT, rc)
    if point['rejected'] < 1:
        sys.exit('Expected a step rejection before reaching the buffered crossing.')
    t = point['results']['t']
    close('buffered crossing', t['value'], 2e-6*math.log(2), 1e-12)
    for j, d in enumerate([2-2*math.log(2), 2*math.log(2)-1], start=1):
        close(f'dT/dtau{j} via R', t['derivatives'][f'R{j}.r']/1e-9, d, .0001)
        close(f'dT/dtau{j} via C', t['derivatives'][f'C{j}.c']/(j*1e3), d, .0001)
    compare(rc, dict(t=1e-11, sample=1e-6, charge=1e-13))

    mirror = HERE.parents[1] / 'examples/cell/mirror.cir'
    copy = call(ADJOINT, mirror)['results']['copy']['derivatives']
    close('mirror reference width', copy['Mref.w'], 10, 1e-8)
    close('mirror copy width', copy['Mcopy.w'], -10, 1e-8)
    compare(mirror, dict(gate=1e-10, ref=1e-15, copy=1e-15))

    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp)/'analog.cir'
        for polarity, sign in (("npn", 1), ("pnp", -1)):
            path.write_text(f"""V1 vdd 0 {sign*5}
Vb b 0 {sign*.67}
R1 vdd c 1k
Q1 c b 0 qmod
.model qmod {polarity} (is=1f bf=100 rb=20 rc=1 re=3)
.op
.measure bias v(c)
""")
            compare(path, dict(bias=1e-9), 2e-5)

        # A voltage source drives one parallel capacitor as well as two
        # equal series ones. dI/dC is -slope or -slope/4 at t=0.
        path.write_text("""V1 a 0 pwl(0 0 1n 1)
C1 a 0 10p
C2 a b 20p
C3 b 0 20p
R1 b 0 1k
.tran to=0.5n maxstep=1p init=given
.measure start i(V1) at=0
.measure final v(b) at=0.5n
.measure charge i(V1) integral
""")
        result = call(ADJOINT,path)['results']['start']
        for i, derivative in enumerate((-1e9, -2.5e8, -2.5e8),1):
            close('source slope',result['derivatives'][f'C{i}.c'],derivative,1e-5)
        compare(path, dict(start=1e-12, final=1e-7, charge=1e-17), .0001)

        path.write_text(path.read_text().replace("to=0.5n","to=1.5n"))
        bad = call(ADJOINT,path,code=1)
        if bad['error']['code'] != 'E_SENSITIVITY' or 'results' in bad:
            sys.exit(f"Undifferentiated source-current jump was accepted: {bad}")

        # Both endpoints round to exactly one. The accepted increment still
        # contains the derivative with respect to storage.
        for device, probe, field in [('I1 0 a 1e-19\nC1 a 0','v(a)','C1.c'),
                                     ('V1 a 0 1e-19\nL1 a 0','i(L1)','L1.l')]:
            path.write_text(f'{device} 1 ic=1\n.tran to=1 init=given\n.measure tiny {probe} at=1\n')
            r = call(ADJOINT,path)['results']['tiny']
            close('tiny increment', r['value'], 1, 0)
            close('sub-ulp derivative', r['derivatives'][field], -1e-19, 1e-32)

        # Initial DC point depends on both R and transistor geometry.
        path.write_text('''Vd rail 0 1.8
Vg g 0 pwl(0 0.7 1n 0.7 1.1n 0.65 2n 0.65)
M1 out g 0 0 m w=2u l=1u
.model m nmos (vto=0.4 kp=100u lambda=0.02)
R1 rail out 20k
C1 out 0 100f
.tran to=2n maxstep=1p rtol=1e-5
.measure bias v(out) at=0
.measure sample v(out,g) at=1.2456n
.measure charge i(Vd) integral from=250p to=1.731n
''')
        compare(path, dict(bias=2e-7, sample=1e-5, charge=1e-18))
        path.write_text('''V1 in 0 1
R1 in a 50
L1 a b 1u ic=1m
C1 b 0 100p ic=0.2
.tran to=10n maxstep=10p init=given
.measure final v(b) at=10n
.measure charge i(V1) integral
''')
        compare(path, dict(final=2e-6, charge=1e-15))
        path.write_text('''V1 a 0 pwl(0 0 1n 1 2n 0)
R1 a 0 1k
.tran to=2n
.measure touch v(a) rise=1 level=1
.measure absent v(a) rise=1 level=2
.measure good i(V1) at=1n
''')
        r = call(ADJOINT, path, code=1)['results']
        if (r['touch']['status'] != 'ambiguous_crossing' or
                r['absent']['status'] != 'no_crossing_in_window' or
                any('derivatives' in r[k] for k in ('touch','absent'))):
            sys.exit(f'Undefined crossing misreported: {r}')
        close('valid result after misses', r['good']['derivatives']['R1.r'], 1e-6, 1e-15)


if __name__ == '__main__':
    main()
