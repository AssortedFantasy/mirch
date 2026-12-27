"""Replay the lost falling edge and optionally audit screening against the full grid."""

import argparse
import json
import math
import subprocess
import sys
import time
from pathlib import Path

from size import REFINE, Fabric, Point, Sizing, Sky130, read_mirch, routing, run, select

# isort: split
from connected import execute, reference
from sky130 import require


def missing_edge(args):
    """At the slow corner the TT winner rises but stays high past the window."""
    args.fabric = Fabric()
    pdk = Sky130(args.cache)
    size = Sizing('pass', 1, 1, 2, 1, 2)
    point = Point('ss', 1.7, 85, 20.0)
    row = run(args, pdk, size, point)
    require('missing fall_out' in (row.get('rejected') or ''), row)
    nets = []
    for expand in (False, True):
        net, area = routing(pdk, args.fabric, size, point, expand)
        require(math.isclose(area, 1.8675), 'pass cell gate area changed')
        # Count all output midpoint crossings in each accepted trace,
        # independently of Mirch's no_crossing_in_window response.
        net.edges.clear()
        net.probes.clear()
        net.pulse('out', False, 1)
        net.meter('final_gate', 'v(mux)', f'at={net.stop_ps}p')
        nets.append(net)
    native, expanded = nets
    a = execute(native, native.native(pdk, *REFINE[-1]), args.mirch, False, True)['values']
    refs, _ = reference(expanded, pdk, args.ngspice, None)
    b = refs[-1]['values']
    require(abs(a['rise_out'] - b['rise_out']) < 0.1e-12, 'rising edge mismatch')
    for signal in ('final_gate', 'final_out'):
        require(abs(a[signal] - b[signal]) < 0.0002, signal)
    require(abs(b['final_out'] - point.supply) < 0.001, b)
    require(0.85 < b['final_gate'] < 0.95, b)

    # A failed solve must not count as a functional exclusion.
    try:
        read_mirch(native, '{"solve":"failed","error":"stall"}', 1)
    except ValueError as exc:
        require(str(exc) == 'stall', exc)
    else:
        raise ValueError('failed solve was accepted')


def compare_reports(screen, full):
    for field in ('sha256', 'limits', 'points', 'fabric', 'winner'):
        require(screen[field] == full[field], f'inconsistent {field}')
    require(screen['winner'] is not None, 'unresolved choice')
    require(len(screen['ranked']) >= 2, 'need two eligible designs')
    require(screen['ranked'][:2] == full['ranked'][:2], 'different finalists')
    require(screen['screen_runs'] < full['screen_runs'], 'nothing screened')
    require(full['screen_runs'] == len(full['designs']) * len(full['points']), 'incomplete grid')
    for i, (a, b) in enumerate(zip(screen['designs'], full['designs'], strict=True)):
        require(a['size'] == b['size'], f'design {i} changed')
        left, right = (rec.get('screen', rec['runs']) for rec in (a, b))
        require([row['point'] for row in right] == full['points'], f'design {i} points')
        require(left == right[: len(left)], f'design {i} screen differs')
        if a['status'] == 'pruned':
            require(a['low'] > a['threshold'], f'design {i} invalid cutoff')
        if i in screen['ranked'][:2]:
            require(a['score'] == b['score'], f'design {i} score differs')
            require(a['reference_score'] == b['reference_score'], f'design {i} ngspice differs')

    # Artificially close the score gap to test refusal to break a tie.
    first, second = screen['ranked'][:2]
    records = screen['designs']
    records[second]['low'] = records[first]['high']
    require('overlap' in (select(records)[1] or ''), 'undecidable comparison was ranked')


def study(args):
    """Time whole commands, then check the choice and each change of winner."""
    args.study.mkdir(parents=True)
    common = [
        sys.executable,
        Path(__file__).with_name('size.py'),
        args.cache,
        '--mirch',
        args.mirch,
        '--ngspice',
        args.ngspice,
        '--jobs',
        str(args.jobs),
    ]
    suites = {
        'screen': ([], [49, 55]),
        'full': (['--full'], [49, 55]),
        'lighter': (['--loads', '10', '5'], [55, 49]),
        'wider': (['--groups', '4'], [55, 49]),
        'fixed': (['--fixed-area-um2', '1'], [55, 49]),
        'typical': (['--corners', 'tt'], [7, 19]),
    }
    results = {}
    with (args.study / 'wall.jsonl').open('x') as f:
        for name, (options, pair) in suites.items():
            path = args.study / (name + '.json')
            start = time.perf_counter()
            proc = subprocess.run([*common, '--report', path, *options], check=False)
            require(proc.returncode == 0, f'{name} failed, inspect {path}')
            report = results[name] = json.loads(path.read_text())
            actual = report['ranked'][:2]
            elapsed = time.perf_counter() - start
            print(json.dumps({'suite': name, 'elapsed_s': elapsed}), file=f, flush=True)
            require(
                actual == pair and report['winner'] == pair[0],
                f'{name} expected {pair} but got {actual}, inspect {path}',
            )
            require(results['screen']['sha256'] == report['sha256'], 'inputs changed during study')
    compare_reports(results['screen'], results['full'])


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('cache', type=Path)
    ap.add_argument('--mirch', type=Path, required=True)
    ap.add_argument('--ngspice', type=Path, required=True)
    ap.add_argument('--jobs', type=int, default=1)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument(
        '--study', type=Path, help='replay both searches and four edits in a new directory'
    )
    mode.add_argument('--compare', type=Path, nargs=2, metavar=('SCREEN', 'FULL'))
    args = ap.parse_args()
    args.mirch = args.mirch.resolve()
    args.ngspice = args.ngspice.resolve()
    try:
        if args.study:
            study(args)
        missing_edge(args)
        if args.compare:
            compare_reports(*(json.loads(path.read_text()) for path in args.compare))
    except (ValueError, OSError, KeyError) as exc:
        sys.exit(str(exc))
