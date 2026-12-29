"""Compare nonlinear ddt meters to the chain rule and integrated charge.

python3 tests/behavior/rates.py out/mirch --show

The expression under ddt models a 1 nF sensor driven by one volt per
unit of x. Its rate drives a 1 kΩ load, or a voltage source with the
same transimpedance. Moving 1 nF outside the derivative must preserve
the reading. Time-domain probes avoid PWL slope breaks. Integration
ends exactly at the first break to include any corner error.
"""
import argparse
from itertools import product
import json
import math
import subprocess


WAVES = {
    'sine': 'sin(0 2 100k)',
    'triangle': 'pwl(0 0 2.5u 2 7.5u -2 10u 0)',
    'ramp': 'pwl(0 0 10u 2)',
    'quadratic': None,
}


def sensor(wave, nonlinear, t):
    # Time is in microseconds. One unit per µs gives one volt on the meter.
    if wave == 'sine':
        w = math.tau/10
        x, dx = 2*math.sin(w*t), 2*w*math.cos(w*t)
    elif wave == 'triangle':
        if 2.5 <= t < 7.5:
            x, dx = 4-.8*t, -.8
        else:
            x, dx = .8*(t if t < 2.5 else t-10), .8
    elif wave == 'ramp':
        x, dx = .2*t, .2
    else:
        x, dx = .01*t*t, .02*t
    if nonlinear:
        return .2*x + .8*math.tanh(x), dx*(.2 + .8/math.cosh(x)**2)
    return x, dx


def deck(wave, nonlinear, current, inside, tol):
    source = WAVES[wave]
    drive = f'Vin in 0 {source}\n' if source else ''
    x = 'v(in)' if source else '(1e10*time*time)'
    q = f'(.2*{x}+.8*tanh({x}))' if nonlinear else x
    rate = f'ddt(1n*{q})' if inside else f'1n*ddt({q})'
    law = (f'Bsensor 0 out I={{{rate}}}\nRmeter out 0 1k' if current else
           f'Bsensor out 0 V={{1k*{rate}}}')
    return f"""{drive}{law}
.tran to=10u maxstep=10n maxsteps=40000 rtol={tol} atol={tol/100}
.measure rising v(out) at=1u
.measure middle v(out) at=3u
.measure late v(out) at=6u
.measure area v(out) integral from=0 to=2.5u
.end
"""


def check(binary, wave, nonlinear, current, inside, tol, method):
    text = deck(wave, nonlinear, current, inside, tol)
    run = subprocess.run([binary, '-', f'tran.method={method}'], input=text, capture_output=True, text=True, timeout=30)
    row = json.loads(run.stdout)
    if run.returncode or row.get('status') != 'ok':
        raise ValueError(row.get('error', row.get('status')))
    items = row['results']
    for key, item in items.items():
        if item['status'] != 'ok' or item['unit'] != ('V*s' if key == 'area' else 'V'):
            raise ValueError(f'{key} {item}')
    errors = []
    for key, t in [('rising', 1), ('middle', 3), ('late', 6)]:
        rate = sensor(wave, nonlinear, t)[1]
        errors.append((key, items[key]['value'] - rate))
    # Integral of the meter voltage divided by 1 kΩ gives the sensor charge.
    q = sensor(wave, nonlinear, 2.5)[0] - sensor(wave, nonlinear, 0)[0]
    errors.append(('area', items['area']['value']*1e6 - q))
    for key, difference in errors:
        if not abs(difference) <= 2*tol:
            raise ValueError(f'{key} error {difference} {"nC" if key == "area" else "V"}')
    return max(abs(e) for _, e in errors[:3]), abs(errors[-1][1]), row['stats']['steps']


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mirch')
    parser.add_argument('--show', action='store_true')
    parser.add_argument('--method', choices=['auto', 'sdirk2', 'bdf', 'trap'], default='auto')
    args = parser.parse_args()
    for tol in [1e-5, 1e-7]:
        results = []
        for case in product(WAVES, [False, True], [False, True], [False, True]):
            try:
                results.append(check(args.mirch, *case, tol, args.method))
            except (ValueError, KeyError, TypeError, subprocess.TimeoutExpired) as error:
                raise SystemExit(f'{error}\n{deck(*case, tol)}') from error
        if args.show:
            voltage, charge, steps = map(max, zip(*results))
            print(f'{len(results)} cases, rtol={tol:g}, largest errors {voltage:g} V '
                  f'and {charge:g} nC, most steps {steps}')


if __name__ == '__main__':
    main()
