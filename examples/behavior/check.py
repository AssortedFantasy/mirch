"""Check behavioral examples against independent continuous-time predictions."""
import argparse
import json
import math
from pathlib import Path
import subprocess


# Maximum step on the second run, one quarter of the value in each deck.
REFINED = {'battery': '.125', 'pi': '25n', 'chirp': '1.25n', 'duals': '1.25n'}


def ramp(x):
    # Response to a unit ramp in x = t/(10 us).
    if x <= 0:
        return 0.
    angle = math.sqrt(7)*x/4
    return x - 1 + math.exp(-.75*x)*(math.cos(angle)-math.sin(angle)/math.sqrt(7))


def servo(us):
    x = us/10
    return 5*(ramp(x)-ramp(x-.2)-.75*(ramp(x-7)-ramp(x-7.2)))


def state(q):
    # Invert the monotone storage curve given an independently known dose.
    lo, hi = 0., 8.
    for _ in range(60):
        x = (lo + hi)/2
        if .2*x + .8*math.tanh(x) < q:
            lo = x
        else:
            hi = x
    return (lo + hi)/2


def predictions(case):
    # A probe body adds an extra sample to the deck on the second run.
    # Compare both the original and the extra samples with continuous time.
    if case == 'pi':
        # The unique peak in the first 70 us is bracketed by 40 and 42 us.
        lo, hi = 40., 42.
        for _ in range(60):
            a, b = (2*lo+hi)/3, (lo+2*hi)/3
            if servo(a) < servo(b):
                lo = a
            else:
                hi = b
        yield 'peak', 'V', servo(lo), 20e-6, None
        yield 'back', 'V', servo(130), 20e-6, None
        for us in (1, 2, 20, 40, 72, 82):
            yield f'v{us}', 'V', servo(us), 20e-6, f'v(out) at={us}u'
    elif case == 'chirp':
        # One cycle goes by each time .125 + t + t^2/20 hits an integer (t in us).
        crossing = (math.sqrt(100+20*(12-.125))-10)*1e-6
        yield 'edge', 's', crossing, 100e-12, None
        yield 'phase', 'V', 15.125, 50e-6, None
        yield 'freq', 'V', 1.5, 1e-3, None
        for us in (1, 3, 9):
            yield f'f{us}', 'V', 1 + us/10, 1e-3, f'v(mhz) at={us}u'
    elif case == 'battery':
        yield 'alarm', 's', 24.05, 1e-4, None
        yield 'low', 'V', 3.905-29.95/6000, 1e-6, None
        yield 'delivered', 'C', 18, 1e-5, None
        yield 'remaining', 'V', .795, 1e-6, None
        yield 'at30', 'V', .8-29.95/3600, 1e-6, 'v(soc) at=30'
        yield 'at90', 'V', .8-18.01/3600, 1e-6, 'v(soc) at=90'
    else:
        x = state(1.5)
        # Electrical work is the integral of x dQ, or x dFlux.
        work = .1*x*x + .8*(x*math.tanh(x)-math.log(math.cosh(x)))
        yield 'cap_work', 'J', -work*1e-9, 50e-15, None
        yield 'coil_work', 'J', -work*1e-6, 50e-12, None
        yield 'net_cap', 'J', 0., 50e-15, None
        yield 'net_coil', 'J', 0., 50e-12, None
        for name, unit, probe in [('v', 'V', 'v(dielectric)'), ('i', 'A', 'i(Lstore)')]:
            yield f'high_{name}', unit, x, 20e-6, None
            yield f'back_{name}', unit, 0., 20e-6, None
            for ns, q in [(500, .45), (1500, 1.45), (2500, 1.05), (3500, .05)]:
                yield f'{name}{ns}', unit, state(q), 20e-6, f'{probe} at={ns}n'


def check(binary, case, method, refine):
    tag = f'{case} {method} {"refined" if refine else "original"}'
    deck = Path(__file__).with_name(f'{case}.cir').read_text()
    expected = {}
    for name, unit, target, tolerance, probe in predictions(case):
        if probe and not refine:
            continue
        if probe:
            deck = deck.replace('.end', f'.measure {name} {probe}\n.end')
        expected[name] = (unit, target, tolerance)
    args = [binary, '-']
    if method != 'auto':
        args.append(f'tran.method={method}')
    if refine:
        args.append('tran.maxstep=' + REFINED[case])
    run = subprocess.run(args, input=deck, text=True, capture_output=True, timeout=30)
    result = json.loads(run.stdout)
    if run.returncode or result.get('status') != 'ok':
        raise ValueError(f'{tag} {result.get("error", result.get("status"))}')
    for name, (unit, target, tolerance) in expected.items():
        item = result['results'][name]
        if item.get('unit') != unit or item.get('status') != 'ok':
            raise ValueError(f'{tag} {name} {item}')
        if not abs(item['value'] - target) <= tolerance:
            raise ValueError(f'{tag} {name} measured {item["value"]}, expected {target} ± {tolerance} {unit}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mirch', type=Path)
    parser.add_argument('--only', choices=REFINED)
    parser.add_argument('--method', choices=['auto', 'sdirk2', 'bdf', 'trap'], default='auto')
    args = parser.parse_args()
    for case in [args.only] if args.only else REFINED:
        for refine in [False, True]:
            try:
                check(args.mirch, case, args.method, refine)
            except (ValueError, KeyError, subprocess.TimeoutExpired) as error:
                raise SystemExit(f'{case}.cir failed. {error}') from error


if __name__ == '__main__':
    main()
