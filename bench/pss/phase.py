"""Compare close-in phase noise to the asymptotic phase of a unit oscillator."""
import argparse
import cmath
import json
import math
import subprocess
import sys

F0 = 1e6 / math.tau
C = 1e-9
R = 1000.


def oscillator(a):
    # Gcancel cancels the deterministic load, leaving both independent
    # fluctuation processes of the film resistor. a couples radius to rate.
    return f"""* A circular orbit whose speed depends on radial displacement
Ikick 0 x pwl(0 0 .1u 2m .5u 2m .6u 0)
Cx x 0 1n
Cy y 0 1n
Rx x 0 film w=1u l=1u
.model film R (rsh=1k kf=1e-24 af=2)
Gcancel 0 x x 0 1m
Bx 0 x I={{1m*(-V(y)+(1-V(x)*V(x)-V(y)*V(y))*(V(x)-({a})*V(y)))}}
By 0 y I={{1m*( V(x)+(1-V(x)*V(x)-V(y)*V(y))*(V(y)+({a})*V(x)))}}
.tran to=100u maxstep=10n rtol=1e-6 atol=1e-9
.end
"""


def spectrum(a, offset, order, node, level):
    # For x = cos(theta), y = sin(theta), d(theta-a log r)/dt is constant.
    # A current from x to ground projects as (sin(theta)+a cos(theta))/C.
    # Flicker also acquires the factor x/R, the signed resistor current.
    # At a rising crossing choose the branch with -sin or cos positive.
    start = -math.acos(level) if node == 'x' else math.asin(level)
    white = math.sqrt(4 * 1.380649e-23 * 300.15/R)
    flicker = math.sqrt(1e-24/1e-12)/R
    projection = {1: (a+1j)/2, -1: (a-1j)/2}
    product = {2: (a+1j)/4, 0: a/2, -2: (a-1j)/4}
    bands = {'Rx': {}, 'Rx.1overf': {}}
    for k in range(-order, order+1):
        integration = cmath.exp(-1j*k*start)/(1j*C*math.tau*offset)
        bands['Rx'][k] = integration * white * projection.get(k, 0)
        bands['Rx.1overf'][k] = integration * flicker * product.get(k, 0)/math.sqrt(abs(offset+k*F0))
    return bands


def measure(mirch, a, offset, order, node, level):
    expected = spectrum(a, offset, order, node, level)
    cmd = [mirch, 'pss', '-', '--rise', node, str(level), '--warmup', '18u',
           '--phase-noise', 'Rx', str(offset), str(order)]
    proc = subprocess.run(cmd, input=oscillator(a), text=True, capture_output=True, timeout=30)
    if proc.returncode:
        raise ValueError(f'{" ".join(cmd)}\n{oscillator(a)}{proc.stderr[:500]}{proc.stdout[:500]}')
    row = json.loads(proc.stdout)
    noise = row['phase_noise']
    contributors = noise['contributors']
    if sorted(s['name'] for s in contributors) != sorted(expected):
        raise ValueError(f'unexpected phase contributors {contributors}')
    error = {'carrier': abs(row['frequency_hz']/F0-1)}
    combined = 0
    for source in contributors:
        name = source['name']
        target = expected[name]
        bands = source['sidebands']
        if [b['k'] for b in bands] != list(target):
            raise ValueError(f'unexpected phase bands {bands}')
        total = sum(abs(v)**2 for v in target.values())
        combined += total
        error[name] = abs(source['phase_rad2_per_hz']/total-1)
        delta = max(abs(complex(b['re'], b['im'])-target[b['k']]) for b in bands)
        error[name+'.bands'] = delta/math.sqrt(total)
    error['phase'] = abs(noise['phase_rad2_per_hz']/combined-1)
    error['ssb'] = abs(noise['ssb_per_hz']*2/combined-1)
    return dict(shear=a, offset_hz=offset, sidebands=order, rise=[node, level],
                expected_phase_rad2_hz=combined, measured_phase_rad2_hz=noise['phase_rad2_per_hz'],
                relative_errors=error)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mirch', default='out/mirch')
    parser.add_argument('--json', action='store_true')
    args = parser.parse_args()
    cases = [(a, f, 2, 'x', 0) for a in (0, .75) for f in (10, 100, 1000)]
    cases += [(.75, 100, 1, 'x', 0), (.75, 100, 4, 'x', .5), (-.75, 100, 2, 'y', 0)]
    for case in cases:
        row = measure(args.mirch, *case)
        if not all(e <= 1e-4 for e in row['relative_errors'].values()):
            sys.exit('Phase-noise discrepancy\n' + json.dumps(row))
        if args.json:
            print(json.dumps(row, allow_nan=False))


if __name__ == '__main__':
    main()
