"""Size a configurable routing mux across SKY130 corners, loads and both edges."""

import argparse
import json
import math
import os
import resource
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from dataclasses import asdict
from hashlib import sha256
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory

from routing import FALL_PS, RISE_PS, Fabric, Point, Sizing, Sky130, routing

# Importing routing sets the path to the shared PDK experiment utilities.
# isort: split
from connected import reference, unit
from sky130 import MANIFEST, require


def metrics(net, data):
    """Require every edge in its own response window before ranking a design."""
    rail_mv = 0
    for node, (inverted, _) in net.edges.items():
        for phase in ('init', 'middle', 'final'):
            expected = net.supply * (inverted != (phase == 'middle'))
            rail_mv = max(rail_mv, 1e3 * abs(data[f'{phase}_{node}'] - expected))
    result = {'rail_mv': rail_mv, 'energy_fj': -net.supply * data['qdd'] * 1e15}
    for node, (inverted, _) in net.edges.items():
        first, second = ('fall', 'rise') if inverted else ('rise', 'fall')
        t1, t2 = (1e12 * data[f'{edge}_{node}'] for edge in (first, second))
        if not RISE_PS <= t1 < FALL_PS <= t2 <= net.stop_ps:
            return result, f'{node} outside edge window'
    for edge, low, high, start, stop in [
        ('rise', 20, 80, RISE_PS, FALL_PS),
        ('fall', 80, 20, FALL_PS, net.stop_ps),
    ]:
        t1, t2 = (1e12 * data[f'{edge}{pct}'] for pct in (low, high))
        mid = 1e12 * data[f'{edge}_out']
        if not start <= t1 < mid < t2 <= stop:
            return result, f'{edge} slew outside edge window'
        result[edge + '_ps'] = mid - 1e12 * data[f'{edge}_a']
        result[edge + '_slew_ps'] = t2 - t1
    return result, None


def guard(net):
    """A second crossing in either direction invalidates a single pulse."""
    for name, (signal, action) in list(net.probes.items()):
        if ' level=' in action:
            net.meter('extra_' + name, signal, action.replace('=1 ', '=2 '))


def read_mirch(net, output, code):
    row = json.loads(output)
    require(row['solve'] == 'ok', row.get('error', output[:400]))
    require((code, row['status']) in ((1, 'incomplete'), (0, 'ok')), output[:400])
    require(row['results'].keys() == net.probes.keys(), 'unexpected probes')
    values, violations = {}, []
    for name, (_, action) in net.probes.items():
        probe = row['results'][name]
        extra = name.startswith('extra_')
        if ' level=' in action and probe['status'] == 'no_crossing_in_window':
            if not extra:
                violations.append('missing ' + name)
            continue
        require(
            probe['status'] == 'ok'
            and probe['unit'] == unit(action)
            and math.isfinite(probe['value']),
            probe,
        )
        values[name] = probe['value']
        if extra:
            violations.append(name)
    if violations:
        return {'values': values, 'rejected': ', '.join(violations)}
    data, why = metrics(net, values)
    return {'values': values, 'metrics': data, 'rejected': why}


def simulate(exe, deck):
    with TemporaryDirectory() as work:
        (Path(work) / 'route.cir').write_text(deck)
        return subprocess.run(
            [exe, 'route.cir'],
            cwd=work,
            check=False,
            text=True,
            capture_output=True,
            timeout=90,
            env=dict(
                os.environ,
                OMP_NUM_THREADS='1',
                OMP_THREAD_LIMIT='1',
                OPENBLAS_NUM_THREADS='1',
                LC_ALL='C',
            ),
        )


# Each triple gives maximum step in ps, relative and absolute tolerance.
SCREEN = (20, 0.005, 0.0001)
REFINE = ((5, 0.0002, 0.000002), (3, 0.00005, 0.0000005))


def run(args, pdk, size, point, controls=SCREEN):
    net, area = routing(pdk, args.fabric, size, point)
    guard(net)
    source = net.native(pdk, *controls)
    result = {
        'point': asdict(point),
        'area_um2': area,
        'controls': controls,
        'sha256': sha256(source.encode()).hexdigest(),
    }
    try:
        process = simulate(args.mirch, source)
        require(
            process.returncode in (0, 1) and process.stdout.strip() and not process.stderr.strip(),
            (process.stderr + process.stdout)[:800],
        )
        result.update(read_mirch(net, process.stdout, process.returncode))
    except (ValueError, KeyError, OSError, subprocess.TimeoutExpired) as exc:
        result['error'] = str(exc)
    return result


def margin(name, value, fine=False):
    """Empirical numerical allowances in ps, fJ or mV."""
    if name == 'energy_fj':
        return 0.01 + 0.01 * abs(value)
    if name == 'rail_mv':
        return 0.2
    return 0.1 if fine else 1.0


def worst(runs):
    rows = [r['metrics'] for r in runs]
    return {
        'delay_ps': max(max(d['rise_ps'], d['fall_ps']) for d in rows),
        'slew_ps': max(max(d['rise_slew_ps'], d['fall_slew_ps']) for d in rows),
        'energy_fj': max(d['energy_fj'] for d in rows),
        'rail_mv': max(d['rail_mv'] for d in rows),
    }


def assess(rec, limits, count, fine=False):
    runs = rec['runs']
    rec.pop('worst', None)
    if any('error' in r for r in runs):
        rec['status'] = 'failed'
        return
    if any(r['rejected'] for r in runs):
        rec['status'] = 'waveform'
        return
    data = rec['worst'] = worst(runs)
    lower, upper = [], []
    for key, limit in limits.items():
        value = data[key]
        if value - margin(key, value, fine) > limit:
            lower.append(key)
        if value + margin(key, value, fine) > limit:
            upper.append(key)
    area, delay = runs[0]['area_um2'], data['delay_ps']
    rec.update(
        score=area * delay,
        low=area * (delay - margin('delay_ps', delay, fine)),
        high=area * (delay + margin('delay_ps', delay, fine)),
        limits=upper,
    )
    if lower:
        rec['status'] = 'excluded'
    elif len(runs) < count:
        rec['status'] = 'partial'
    else:
        rec['status'] = 'borderline' if upper else 'eligible'


def search(sizes, points, limits, simulate_one, jobs, full):
    """A maximum can only increase when another operating point is added."""
    records = [{'size': asdict(size), 'runs': []} for size in sizes]

    def execute(item):
        index, point = item
        return simulate_one(sizes[index], point)

    def batch(indices, selected):
        tasks = list(product(indices, selected))
        for (index, _), run_data in zip(tasks, pool.map(execute, tasks), strict=True):
            records[index]['runs'].append(run_data)
        for index in indices:
            assess(records[index], limits, len(points))

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        batch(range(len(sizes)), points if full else points[:1])
        queue = sorted(
            (i for i, row in enumerate(records) if row['status'] == 'partial'),
            key=lambda i: records[i]['low'],
        )
        while queue:
            upper = sorted(row['high'] for row in records if row['status'] == 'eligible')
            if len(upper) >= 2 and records[queue[0]]['low'] > upper[1]:
                for i in queue:
                    records[i].update(status='pruned', threshold=upper[1])
                break
            n = math.ceil(jobs / (len(points) - 1))
            batch(queue[:n], points[1:])
            queue = queue[n:]
    return records


def refine(args, pdk, records):
    """Retest contenders for the first two places at two tighter settings."""
    bounds = sorted(r['high'] for r in records if r['status'] == 'eligible')
    cutoff = bounds[1] if len(bounds) > 1 else math.inf
    contenders = [
        i
        for i, r in enumerate(records)
        if r['status'] in ('eligible', 'borderline') and r['low'] <= cutoff
    ]
    tasks = [
        (i, row, controls) for i in contenders for row in records[i]['runs'] for controls in REFINE
    ]

    def solve(item):
        index, row, controls = item
        return run(args, pdk, Sizing(**records[index]['size']), Point(**row['point']), controls)

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for (i, _, controls), data in zip(tasks, pool.map(solve, tasks), strict=True):
            key = 'middle' if controls == REFINE[0] else 'fine'
            records[i].setdefault(key, []).append(data)
    for i in contenders:
        rec = records[i]
        for coarse, middle, fine in zip(rec['runs'], rec['middle'], rec['fine'], strict=True):
            for row in (middle, fine):
                if row.get('error') or row['rejected']:
                    return f'design {i} {row["point"]} refinement {row.get("error") or row["rejected"]}'
            for k, value in fine['metrics'].items():
                if abs(value - coarse['metrics'][k]) > margin(k, value):
                    return f'design {i} {fine["point"]} {k} exceeds screening allowance'
                if abs(value - middle['metrics'][k]) > margin(k, value, fine=True) / 2:
                    return f'design {i} {fine["point"]} {k} unstable at refinement'
        rec['screen'] = rec['runs']
        rec['runs'] = rec.pop('fine')
        old_status, old_high = rec['status'], rec['high']
        assess(rec, args.limits, len(rec['runs']), fine=True)
        if old_status == 'eligible' and (rec['status'] != 'eligible' or rec['high'] > old_high):
            return f'design {i} lost its pruning bound at refinement'


def select(records):
    """Do not announce a winner when an unresolved rival could beat it."""
    ranked = sorted(
        (i for i, r in enumerate(records) if r['status'] == 'eligible'),
        key=lambda i: records[i]['score'],
    )
    if any(r['status'] == 'failed' for r in records):
        return ranked, 'solver or protocol failure'
    if not ranked:
        return ranked, 'no candidate passes all constraints with margin'
    best = ranked[0]
    for i, rec in enumerate(records):
        if i == best or rec['status'] not in ('eligible', 'borderline', 'pruned'):
            continue
        if rec['low'] <= records[best]['high']:
            return ranked, f'score intervals overlap for designs {best} and {i}'
    return ranked, None


def audit(args, pdk, size, run_data):
    point = Point(**run_data['point'])
    net, _ = routing(pdk, args.fabric, size, point, expand=True)
    # connected.measures counts every edge only at 50% for multi-pulse
    # nodes. Here every threshold must have exactly one rise and one fall.
    edges, net.edges = net.edges, {}
    refs, drift = reference(net, pdk, args.ngspice, None)
    net.edges = edges
    data, why = metrics(net, refs[-1]['values'])
    require(not why, why)
    prior, why = metrics(net, refs[-2]['values'])
    require(not why, why)
    error = {k: abs(run_data['metrics'][k] - value) for k, value in data.items()}
    shift = {k: abs(prior[k] - value) for k, value in data.items()}
    return {'metrics': data, 'error': error, 'shift': shift, 'drift': drift, 'reference': refs}


def check_finalists(args, pdk, records, finalists):
    tasks = [(i, row) for i in finalists for row in records[i]['runs']]

    def check(item):
        index, row = item
        size = Sizing(**records[index]['size'])
        try:
            return audit(args, pdk, size, row)
        except (OSError, ValueError, KeyError, subprocess.TimeoutExpired) as exc:
            return {'failure': str(exc)}

    with ThreadPoolExecutor(max_workers=args.jobs) as pool:
        for (_, row), result in zip(tasks, pool.map(check, tasks), strict=True):
            row['audit'] = result
    for i in finalists:
        runs = records[i]['runs']
        for row in runs:
            result = row['audit']
            if 'failure' in result:
                return f'design {i} {row["point"]} {result["failure"]}'
            for key, error in result['error'].items():
                if error + result['shift'][key] > margin(key, result['metrics'][key], fine=True):
                    return f'design {i} {row["point"]} {key} deviation {error} drift {result["shift"][key]}'
        values = records[i]['reference_worst'] = worst([r['audit'] for r in runs])
        if any(values[k] > v for k, v in args.limits.items()):
            return f'design {i} fails constraints in ngspice'
        records[i]['reference_score'] = values['delay_ps'] * runs[0]['area_um2']
    if len(finalists) > 1:
        a, b = (records[i]['reference_score'] for i in finalists)
        if a >= b:
            return 'ngspice disagrees with score ordering'


def emit(args, pdk, sizes, records, points, selected):
    args.emit.mkdir(parents=True)
    for i, point in product(selected, points):
        stem = f'{i}-{point.corner}-{point.load_ff}f'
        net, _ = routing(pdk, args.fabric, sizes[i], point)
        controls = records[i]['runs'][0]['controls']
        (args.emit / f'{stem}.cir').write_text(net.native(pdk, *controls))
        guard(net)
        (args.emit / f'{stem}-guarded.cir').write_text(net.native(pdk, *controls))
        net, _ = routing(pdk, args.fabric, sizes[i], point, expand=True)
        (args.emit / f'{stem}-ng.cir').write_text(net.ngspice(pdk, 1, 1e-7, trace=True))


def digest(path):
    result = sha256()
    with path.open('rb') as f:
        while chunk := f.read(1 << 20):
            result.update(chunk)
    return result.hexdigest()


def main(args):
    start = time.perf_counter()

    def identity():
        paths = {'manifest': MANIFEST, 'mirch': args.mirch, 'ngspice': args.ngspice}
        return {k: digest(v) for k, v in paths.items() if v}

    hashes = identity()
    pdk = Sky130(args.cache)
    sizes = [
        Sizing(*x)
        for x in product(
            args.switch, args.first, args.second, args.restore, args.drive_n, args.drive_p
        )
    ]
    points = [Point(c, *pdk.corners[c], load) for c, load in product(args.corners, args.loads)]
    report = {
        'command': sys.argv,
        'sha256': hashes,
        'fabric': asdict(args.fabric),
        'limits': args.limits,
        'points': list(map(asdict, points)),
    }
    with args.report.open('x') as output:
        records = report['designs'] = search(
            sizes, points, args.limits, lambda s, p: run(args, pdk, s, p), args.jobs, args.full
        )
        screen_runs = sum(len(row['runs']) for row in records)
        refinement_error = refine(args, pdk, records)
        ranked, reason = select(records)
        reason = refinement_error or reason
        report.update(
            search_s=time.perf_counter() - start,
            ranked=ranked,
            screen_runs=screen_runs,
            simulations=screen_runs + sum(2 * len(row.get('middle', [])) for row in records),
        )
        if not reason and args.ngspice:
            reason = check_finalists(args, pdk, records, ranked[:2])
        if args.emit:
            emit(args, pdk, sizes, records, points, ranked[:2])
        if hashes != identity():
            reason = 'executable or manifest changed during search'
        report.update(
            unresolved=reason,
            winner=None if reason else ranked[0],
            elapsed_s=time.perf_counter() - start,
            worker_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            simulator_kib=resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        )
        print(json.dumps(report, allow_nan=False), file=output)
    if reason:
        first = next(
            (
                f'design {i} {r["point"]} {r["error"]}'
                for i, rec in enumerate(records)
                for r in rec['runs']
                if 'error' in r
            ),
            reason,
        )
        raise ValueError(f'{first}. See {args.report}')
    if args.show:
        print(
            f'{screen_runs} / {len(sizes) * len(points)} points, '
            f'{report["simulations"] - screen_runs} refinement solves, '
            f'{report["search_s"]:.3f} s search'
        )
        if args.ngspice:
            print(f'{min(len(ranked), 2)} finalist(s) checked against expanded ngspice traces')
        for label, i in zip(('winner', 'rival'), ranked[:2]):
            r = records[i]
            print(
                label,
                i,
                r['size'],
                'area_delay_um2_ps',
                round(r['score'], 5),
                'area_um2',
                round(r['runs'][0]['area_um2'], 6),
                {k: round(v, 4) for k, v in r['worst'].items()},
            )


def arguments():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('cache', type=Path)
    ap.add_argument('--mirch', type=Path, required=True)
    ap.add_argument(
        '--ngspice', type=Path, help='verify two finalists with refined expanded traces'
    )
    ap.add_argument('--report', type=Path, required=True)
    ap.add_argument('--emit', type=Path, help='new directory for editable finalist decks')
    ap.add_argument('--show', action='store_true')
    ap.add_argument('--jobs', type=int, default=1)
    ap.add_argument('--full', action='store_true', help='simulate every operating point')
    ap.add_argument('--switch', nargs='+', choices=['pass', 'tg'], default=['pass', 'tg'])
    ap.add_argument('--corners', nargs='+', choices=Sky130.corners, default=['ss', 'tt', 'ff'])
    ap.add_argument('--loads', nargs='+', type=float, default=[20.0, 5.0], help='loads in fF')
    for key in ('first', 'second', 'restore', 'drive-n', 'drive-p'):
        ap.add_argument(
            '--' + key,
            type=int,
            nargs='+',
            default=[1, 2, 4] if key == 'drive-p' else [1, 2],
            help='parallel device counts',
        )
    for key, default in asdict(Fabric()).items():
        ap.add_argument('--' + key.replace('_', '-'), type=type(default), default=default)
    defaults = {'delay_ps': 900.0, 'slew_ps': 225.0, 'energy_fj': 240.0, 'rail_mv': 20.0}
    for key, default in defaults.items():
        ap.add_argument('--' + key.replace('_', '-'), type=float, default=default)
    args = ap.parse_args()
    for key, value in vars(args).items():
        items = value if isinstance(value, list) else [value]
        if len(items) != len(set(items)):
            ap.error(f'duplicate values for {key}')
        if key == 'fixed_area_um2':
            if not math.isfinite(value) or value < 0:
                ap.error('fixed area must be finite and nonnegative')
            continue
        if any(type(x) in (int, float) and (x <= 0 or not math.isfinite(x)) for x in items):
            ap.error(f'{key} must be finite and positive')
    if args.emit and args.emit.exists():
        ap.error(f'output directory {args.emit} already exists')
    args.fabric = Fabric(**{k: getattr(args, k) for k in asdict(Fabric())})
    args.limits = {k: getattr(args, k) for k in defaults}
    args.mirch = args.mirch.resolve()
    if args.ngspice:
        args.ngspice = args.ngspice.resolve()
    return args


if __name__ == '__main__':
    try:
        main(arguments())
    except (OSError, ValueError) as exc:
        sys.exit(str(exc))
