"""Check the generated inverter.mi against the pinned ngspice wrappers."""
import argparse
from bisect import bisect_left
import json
import math
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from replay import run, skyfamily

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'bench/pdk'))
from measure import budget, crossing, integrate, require


def reference(work, args, corner, width_nm, step):
    lines = [f'Raw inverter {corner}', '.temp 25',
             '.option scale=1u klu reltol=1e-7 abstol=1e-15 vntol=1e-10 trtol=1']
    for suffix in (corner, 'mismatch'):
        for device in ('nfet_01v8', 'pfet_01v8'):
            path = args.root / f'pr/cells/{device}/sky130_fd_pr__{device}__{suffix}.corner.spice'
            lines.append(f'.include "{path}"')
    lines.extend([f'.include "{args.root}/pr/models/parameters/lod.spice"',
                  'Vin a 0 pulse(0 1.8 500p 50p 50p 2n 5n)', 'Vdd vdd 0 1.8',
                  f'Xn y a 0 0 sky130_fd_pr__nfet_01v8 w={width_nm/1000} l=.15',
                  'Xp y a vdd vdd sky130_fd_pr__pfet_01v8 w=1 l=.15', 'Cload y 0 5f',
                  '.control', 'set numdgt=17', 'set wr_singlescale',
                  f'tran {step}p 5n 0 {step}p', 'wrdata wave v(a) v(y) i(vdd)',
                  '.endc', '.end'])
    work.mkdir()
    (work / 'raw.cir').write_text('\n'.join(lines) + '\n')
    run(work, [args.ngspice, '-n', '-b', 'raw.cir'])
    with (work / 'wave').open() as trace:
        t, a, y, current = zip(*(map(float, line.split()) for line in trace), strict=True)
    require(t[0] == 0 and abs(t[-1]-5e-9) < 1e-21 and all(x < z for x, z in zip(t, t[1:])),
            'invalid raw trace interval')
    n = bisect_left(t, 2e-9)
    low = y[n-1] + (y[n]-y[n-1]) * (2e-9-t[n-1]) / (t[n]-t[n-1])
    result = {}
    for indices, up in ((slice(None, n+1), True), (slice(n, None), False)):
        start = crossing(t[indices], a[indices], .9, up, 'input')
        stop = crossing(t[indices], y[indices], .9, not up, 'output')
        result['fall_delay' if up else 'rise_delay'] = stop - start
    q = integrate(t, current)
    require(q < 0 and abs(low) < .001 and abs(y[-1]-1.8) < .001, 'invalid raw supply or swing')
    return dict(result, low=low, high=y[-1], charge=q, energy=-1.8*q)


def check(work, args, corner, width_nm):
    edit = [] if width_nm == 650 else [f'pull_down.w={width_nm}nm']
    native = json.loads(run(work, [args.mirch, 'design/inverter.mi', *edit]))
    require(native['status'] == native['solve'] == 'ok', 'generated design did not solve')
    units = dict(rise_delay='s', fall_delay='s', energy='J', charge='C', low='V', high='V')
    result = {}
    for key, unit in units.items():
        item = native['results'][key]
        require(item['unit'] == unit and item['status'] == 'ok', f'invalid {key} {item}')
        result[key] = item['value']
    coarse = reference(work / f'coarse{width_nm}', args, corner, width_nm, .5)
    fine = reference(work / f'fine{width_nm}', args, corner, width_nm, .25)
    for key, value in fine.items():
        metric = {'s': 'delay', 'J': 'energy', 'C': 'qload'}.get(units[key])
        tolerance = budget(metric, value) if metric else .001
        for label, readings, fraction in [('refinement', coarse, .1), ('Mirch', result, 1)]:
            actual = readings[key]
            require(math.isfinite(actual) and abs(actual-value) <= fraction*tolerance,
                    f'{label} {key} {actual} vs raw {value} {units[key]}')
    return dict(corner=corner, width_nm=width_nm, mirch=result, raw_05ps=coarse, raw_025ps=fine)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--mirch', type=Path, required=True)
    parser.add_argument('--ngspice', type=Path, required=True)
    parser.add_argument('--corner', choices=skyfamily.CORNERS)
    parser.add_argument('--report', type=Path)
    args = parser.parse_args()
    args.root, args.ngspice, args.mirch = args.root.resolve(), args.ngspice.resolve(), args.mirch.resolve()
    if '"' in str(args.root):
        parser.error('quote in raw ngspice include path')
    rows = []
    for corner in ([args.corner] if args.corner else skyfamily.CORNERS):
        with TemporaryDirectory() as tmp:
            try:
                run(tmp, [args.mirch, 'pdk', 'init', 'sky130', 'design', '--cache', args.root,
                          '--corner', corner])
                for width in (650, 652):
                    rows.append(check(Path(tmp), args, corner, width))
                # A 2 nm edit can move delay by much less than the absolute
                # cell budget. Check the change itself to catch stale binding.
                before, after = rows[-2:]
                for edge in ('rise_delay', 'fall_delay'):
                    observed = after['mirch'][edge] - before['mirch'][edge]
                    reference_delta = after['raw_025ps'][edge] - before['raw_025ps'][edge]
                    require(observed * reference_delta > 0 and abs(observed-reference_delta) < 2e-15,
                            f'652 nm {edge} change {observed} vs raw {reference_delta} s')
            except (ValueError, OSError, KeyError) as exc:
                parser.error(f'--corner {corner} {exc}')
    if args.report:
        with args.report.open('x') as report:
            for row in rows:
                print(json.dumps(row, allow_nan=False), file=report)
