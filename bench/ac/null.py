"""Do a null and its two nearest binary64 neighbours get different answers?"""

import argparse
from fractions import Fraction as F
import json
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


def exact(r, a, s, b, capacitive, load):
    """Independent KCL in real coordinates, exact for the supplied binary64 omega."""
    g, h = 1/F(r), 1/F(s)
    shunt = 1/F(load) if load else F(0)
    y, z = g+shunt, h+shunt
    u = v = F(0)
    if capacitive:
        u, v = F(math.tau)*F(a), F(math.tau)*F(b)
    else:
        y += 1/F(a)
        z += 1/F(b)
    rows = [
        [y, -u, -shunt, 0, g],
        [u, y, 0, -shunt, 0],
        [-shunt, 0, z, -v, h],
        [0, -shunt, v, z, 0],
    ]
    for i, row in enumerate(rows):
        pivot = row[i]
        row[:] = [term/pivot for term in row]
        for j, other in enumerate(rows):
            if i != j:
                other[:] = [x - other[i]*y for x, y in zip(other, row)]
    return complex(rows[0][-1]-rows[2][-1], rows[1][-1]-rows[3][-1])


def product(a, b):
    """Dekker's two-product on the modest exponents in this experiment."""
    def split(x):
        t = (2**27+1)*x
        hi = t-(t-x)
        return hi, x-hi
    ah, al = split(a)
    bh, bl = split(b)
    p = a*b
    return p, (((ah*bh-p)+ah*bl)+al*bh)+al*bl


def recover(r, a, s, b, capacitive, load):
    """Round only after cancelling the two cross-products of the original values."""
    if capacitive:
        top = 1j*math.tau*math.fsum((*product(s, b), *product(-r, a)))
        left, right = 1+1j*math.tau*r*a, 1+1j*math.tau*s*b
        impedance = r/left + s/right
    else:
        top = math.fsum((*product(a, s), *product(-r, b)))
        left, right = a+r, b+s
        impedance = a*r/left + b*s/right
    gain = top/(left*right)
    return gain/(1+impedance/load) if load else gain


def trial(binary, path, generic, r, a, s, b, capacitive, load):
    kind = 'C' if capacitive else 'R'
    link = f'R5 a b {load}\n' if load else ''
    path.write_text(f"""V1 v 0 ac 1
R1 v a {r}
{kind}2 a 0 {a}
R3 v b {s}
{kind}4 b 0 {b}
{link}.ac freq=1
.measure re v(a,b) real
.measure im v(a,b) imag
.measure phi v(a,b) phase
.end
""", encoding='ascii')
    args = [binary, '--generic', path] if generic else [binary, path]
    run = subprocess.run(args, text=True, capture_output=True, timeout=10)
    if run.returncode not in (0, 1, 2):
        raise RuntimeError(run.stderr or run.stdout)
    data = json.loads(run.stdout)
    if data.get('solve') != 'ok':
        raise RuntimeError(data)
    obs = data['results']
    return (data['stats'], complex(obs['re']['value'], obs['im']['value']), obs['phi'])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mirch', type=Path, default=Path('out/mirch'))
    parser.add_argument('--check', action='store_true', help='fail if Mirch misses a decision')
    args = parser.parse_args()
    # The tempting single-line replacement a*s - r*b also loses a signal.
    # The right arm is ten times the left, then b moves down one ulp.
    r, a = 298336708., 211736865.
    s, b = r*10, math.nextafter(a*10, 0)
    control = (r, a, s, b, False, 0)
    signal = exact(*control)
    if a*s != r*b or not signal or abs(recover(*control)-signal) > 1e-15*abs(signal):
        raise AssertionError((control, signal, recover(*control)))

    misses = 0
    with TemporaryDirectory() as d:
        for r, a, s, nominal, reactive in [(1., 3., 13., 39., False),
                                            (1., 13/128, 13., 1/128, True)]:
            for load in [0., 5.]:
                for delta in [0, -1, 1]:
                    b = math.nextafter(nominal, delta*math.inf) if delta else nominal
                    case = (r, a, s, b, reactive, load)
                    ref = exact(*case)
                    candidate = recover(*case)
                    if abs(candidate-ref) > 1e-15*abs(ref):
                        raise AssertionError((case, candidate, ref))
                    for generic in (False, True):
                        stats, measured, phi = trial(args.mirch, Path(d)/'bridge.cir', generic, *case)
                        if not ref:
                            good = measured == 0 and phi['status'] == 'undefined_phase'
                        else:
                            expected = math.degrees(math.atan2(ref.imag, ref.real))
                            good = (phi['status'] == 'ok' and
                                    abs(math.remainder(phi['value']-expected, 360)) < 1e-6 and
                                    abs(measured-ref) < 1e-8*abs(ref))
                        misses += not good
                        print(json.dumps(dict(method=stats['method'], capacitive=reactive,
                                  load_ohm=load or None, detune=delta, bottom=b,
                                  exact_V=[ref.real, ref.imag], actual_V=[measured.real, measured.imag],
                                  candidate_V=[candidate.real, candidate.imag], phase=phi, ok=good,
                                  backward=stats['worst_backward_error']), allow_nan=False))
    if args.check and misses:
        raise SystemExit(f'{misses} incorrect null or detuning decisions')


if __name__ == '__main__':
    main()
