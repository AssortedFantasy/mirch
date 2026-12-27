"""Can a 14-of-16 route meet 440 ps if just one mux net has extra load?"""

import argparse
import json
import subprocess
import sys
from pathlib import Path

from connected import compare, execute, quantities
from networks import select_bus
from sky130 import PDK, require


def cases():
    for load in (8, 10, 11, 12):
        for size in range(1, 7):
            yield f'{load}f_m{size}', size, {0: (size, load)}
    yield 'load_on_idle', 2, {15: (2, 12)}
    yield 'boost_by_one', 2, {0: (3, 12)}
    yield 'boost_by_three', 2, {0: (5, 12)}
    yield 'boost_idle', 2, {15: (3, 12)}
    # Keep the number of switch units fixed. Swap the borrowed lane's
    # traffic with an ordinary lane by exchanging their physical labels.
    yield 'borrow_idle', 2, {0: (3, 12), 15: (1, 8)}
    yield 'borrow_active', 2, {0: (3, 12), 1: (1, 8)}
    yield 'both_idle', 2, {14: (3, 12), 15: (1, 8)}
    yield 'only_donor', 2, {14: (3, 12), 1: (1, 8)}


def trial(pdk, args, size, overrides):
    net = select_bus(pdk, size, 'n14', overrides=overrides)
    require(sum(line.startswith('M') for line in net.lines) == 118, 'expected 16 explicit lanes')
    decks = {
        'ng': net.ngspice(pdk, 1, 1e-7, trace=True),
        'ng_fine': net.ngspice(pdk, .5, 2e-8, trace=True),
        'mirch': net.native(pdk, 2, 1e-4, 1e-6),
        'mirch_fine': net.native(pdk, .5, 2e-5, 2e-7),
    }
    if args.quarter:
        decks['ng_quarter'] = net.ngspice(pdk, .25, 2e-8, trace=True)
        decks['mirch_quarter'] = net.native(pdk, .25, 1e-5, 1e-7)

    runs = {}
    for name, source in decks.items():
        ng = name.startswith('ng')
        binary = args.ngspice if ng else args.mirch
        result = execute(net, source, binary.resolve(), ng, trace=True)
        values = result['values']
        delays = [values[f'rise_z{i}'] - values['rise_a'] for i in range(14)]
        runs[name] = dict(
            sha256=result['sha256'], values=values, lane_s=delays, **quantities(net, values)
        )

    checks = [
        ('ng', 'ng_fine', .1), ('mirch', 'mirch_fine', .1),
        ('mirch', 'ng_fine', 1), ('mirch_fine', 'ng_fine', 1),
    ]
    if args.quarter:
        checks.extend([
            ('ng_fine', 'ng_quarter', .1), ('mirch_fine', 'mirch_quarter', .1),
            ('mirch_quarter', 'ng_quarter', 1),
        ])
    for a, b, limit in checks:
        errors = compare(net, runs[a]['values'], runs[b]['values'])
        for error in errors.values():
            require(error['fraction'] <= limit, f'{a} vs {b}: {error}')
    verdicts = {run['on_time'] for run in runs.values()}
    delays = [run['delay_s'] for run in runs.values()]
    spread = max(delays) - min(delays)
    margin = min(abs(run['deadline_margin_s']) for run in runs.values())
    require(len(verdicts) == 1 and margin > 10 * spread,
            f'unresolved deadline, delay range {min(delays)} to {max(delays)} s')
    return dict(size=size, overrides=overrides, spread_s=spread, runs=runs)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('cache', type=Path)
    parser.add_argument('--mirch', type=Path, required=True)
    parser.add_argument('--ngspice', type=Path, required=True)
    parser.add_argument('--cases', nargs='+', choices=[name for name, *_ in cases()])
    parser.add_argument('--quarter', action='store_true', help='also check 0.25 ps step caps')
    parser.add_argument('--json', action='store_true', help='one full record per line')
    args = parser.parse_args()
    try:
        pdk = PDK(args.cache)
    except (ValueError, OSError) as exc:
        sys.exit(str(exc))
    if not args.json:
        print('case             Mirch ps  ngspice ps   lane 0 ps   spread fs   440 ps')
    for name, size, overrides in cases():
        if args.cases and name not in args.cases:
            continue
        try:
            result = trial(pdk, args, size, overrides)
        except (ValueError, subprocess.TimeoutExpired, OSError) as exc:
            sys.exit(f'{name}: {exc}')
        if args.json:
            print(json.dumps(dict(case=name, **result), allow_nan=False), flush=True)
            continue
        suffix = '_quarter' if args.quarter else '_fine'
        m = result['runs']['mirch' + suffix]
        n = result['runs']['ng' + suffix]
        verdict = 'pass' if m['on_time'] else 'miss'
        print(
            f"{name:15} {m['delay_s'] * 1e12:9.3f} {n['delay_s'] * 1e12:11.3f} "
            f"{m['lane_s'][0] * 1e12:11.3f} {result['spread_s'] * 1e15:11.3f}   {verdict}",
            flush=True,
        )


if __name__ == '__main__':
    main()
