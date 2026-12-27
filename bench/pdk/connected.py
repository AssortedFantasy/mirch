"""Compare connected SKY130 designs one engineering measurement at a time."""

import argparse
import json
import math
import os
import re
import resource
import statistics
import subprocess
import sys
import time
from bisect import bisect_left
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory

from networks import DESIGNS
from sky130 import MANIFEST, PDK, require


def unit(action):
    if action == 'integral':
        return 'C'
    if ' level=' in action:
        return 's'
    return 'V'


def budget(u, value):
    if u == 's':
        return 1e-12
    if u == 'C':
        return 1e-17 + 0.01 * abs(value)
    return 0.0002


def check_levels(net, values):
    if net.name.startswith('select'):
        require(abs(values['before_sel'] - net.supply) < 1e-3 and abs(values['before_off']) < 1e-3,
                'configuration unsettled before launch')
    for node, (high, count) in net.edges.items():
        for tag, expected in [('init', high), ('final', high != bool(count % 2))]:
            v = values[tag + '_' + node]
            require(
                abs(v - expected * net.supply) < 0.2 * net.supply,
                f'{node} {tag} expected logic {int(expected)}, got {v} V',
            )


def measures(net, data):
    """Interpolate crossings and independently count every observed logic edge."""
    t = data['time']
    require(t[0] == 0 and abs(t[-1] - net.stop_ps * 1e-12) < 1e-21, 'truncated run')
    require(all(b > a for a, b in zip(t, t[1:])), 'nonmonotone time')
    for name, values in data.items():
        require(
            len(values) == len(t) and all(map(math.isfinite, values)), f'invalid samples for {name}'
        )

    def edges(v, level):
        for j, (a, b) in enumerate(zip(v, v[1:])):
            if a < level <= b or b <= level < a:
                yield b > a, t[j] + (t[j + 1] - t[j]) * (level - a) / (b - a)

    for node, (high, count) in net.edges.items():
        actual = list(edges(data[f'v({node})'], net.supply / 2))
        expected = [high == bool(i % 2) for i in range(count)]
        if [r for r, _ in actual] != expected:
            raise ValueError(f'{node} expected {expected}, observed {actual[:5]}')
    result = {}
    for key, (signal, action) in net.probes.items():
        v = data[signal.lower()]
        if action == 'integral':
            result[key] = math.fsum(
                0.5 * (j + i) * (b - a) for i, j, a, b in zip(v, v[1:], t, t[1:])
            )
        elif action in ('max', 'min'):
            result[key] = (max if action == 'max' else min)(v)
        elif action.startswith('at='):
            at = float(action[3:].removesuffix('p')) * 1e-12
            if at == 0:
                result[key] = v[0]
            elif abs(at - t[-1]) < 1e-21:
                result[key] = v[-1]
            else:
                i = bisect_left(t, at)
                result[key] = v[i - 1] + (v[i] - v[i - 1]) * (at - t[i - 1]) / (t[i] - t[i - 1])
        else:
            edge, level = action.split(' level=')
            direction, number = edge.split('=')
            hits = [x for rise, x in edges(v, float(level)) if rise == (direction == 'rise')]
            if signal[2:-1] not in net.edges:
                require(len(hits) == 1, f'{key} expected one crossing, found {hits[:5]}')
            require(len(hits) >= int(number), f'{key} missing crossing')
            result[key] = hits[int(number) - 1]
    check_levels(net, result)
    return result


def read_trace(net, path, ng):
    if ng:
        signals = {}
        for i, group in enumerate(net.groups()):
            with (path / f'wave{i}').open() as f:
                rows = [tuple(map(float, row.split())) for row in f]
            cols = dict(zip(['time', *group], zip(*rows, strict=True), strict=True))
            require(i == 0 or cols['time'] == signals['time'], 'ngspice scales differ')
            signals.update(cols)
        return signals

    signals = {key: [] for key in ['time', *net.signals()]}
    with (path / 'wave').open() as f:
        header = f.readline().strip().lower().split(',')
        chosen = [header.index(name) for name in signals]
        for line in f:
            row = line.split(',')
            for seq, i in zip(signals.values(), chosen):
                seq.append(float(row[i]))
    return signals


def reported(net, text, ng):
    if ng:
        pairs = re.findall(r'^(\S+)\s+=\s+(\S+)', text, re.MULTILINE)
        result = {k: float(v) for k, v in pairs if k in net.probes}
        require(result.keys() == net.probes.keys(), f'missing {net.probes.keys() - result.keys()}')
    else:
        data = json.loads(text)
        require(data['status'] == data['solve'] == 'ok', data.get('error', text[:500]))
        result = {}
        for key, (_, action) in net.probes.items():
            item = data['results'][key]
            require(item['status'] == 'ok' and item['unit'] == unit(action), item)
            result[key] = item['value']
    require(all(map(math.isfinite, result.values())), 'nonfinite measurements')
    check_levels(net, result)
    return result


def execute(net, source, exe, ng, trace=False):
    with TemporaryDirectory() as work:
        path = Path(work)
        (path / 'case.cir').write_text(source)
        command = ['-b', '-n'] if ng else ['--trace', 'wave'] if trace else []
        launched = time.perf_counter_ns()
        run = subprocess.run(
            [exe, *command, 'case.cir'],
            cwd=work,
            check=False,
            capture_output=True,
            text=True,
            timeout=300,
            env=dict(
                os.environ,
                OMP_NUM_THREADS='1',
                OMP_THREAD_LIMIT='1',
                OPENBLAS_NUM_THREADS='1',
                LC_ALL='C',
            ),
        )
        process_s = (time.perf_counter_ns() - launched) * 1e-9
        log = run.stderr + run.stdout
        if run.returncode:
            raise ValueError(log[:700])
        if ng:
            fault = re.search(
                r'^.*(?:warning:|error:|failed!|aborted|unrecognized).*$',
                log,
                re.IGNORECASE | re.MULTILINE,
            )
            if fault:
                reason = fault[0][:600]
                if net.name.startswith('sense'):
                    # An absent edge can also mean the latch chose the wrong side.
                    # Retain completed terminal measurements for diagnosis only.
                    finals = re.findall(r'^final_y[pn]\s+=\s+\S+', log, re.MULTILINE)
                    if finals:
                        reason += ' (' + ', '.join(finals) + ')'
                raise ValueError(reason)
            require('Using KLU' in log, 'missing KLU')
            rows = re.findall(r'No. of Data Rows\s*:\s*(\d+)', log)
            require(len(rows) == 1, f'expected one transient run, observed {rows}')
            stats = dict(points=int(rows[0]))
        else:
            stats = json.loads(run.stdout)['stats']
        if trace:
            result = measures(net, read_trace(net, path, ng))
        else:
            result = reported(net, run.stdout, ng)
    return dict(
        sha256=sha256(source.encode()).hexdigest(), stats=stats, process_s=process_s, values=result
    )


def compare(net, test, ref):
    """Keep separate maxima and witnesses for unlike physical quantities."""
    errors = {}
    for key, (_, action) in net.probes.items():
        u = unit(action)
        delta = abs(test[key] - ref[key])
        rel = delta / budget(u, ref[key])
        if u not in errors or errors[u]['fraction'] < rel:
            errors[u] = dict(probe=key, fraction=rel, absolute=delta)
    return errors


def check_audit(net, a, b, ng):
    for k, (_, action) in net.probes.items():
        u = unit(action)
        # ngspice prints six significant digits in its .measure transcript.
        tolerance = (
            {'s': 6e-15, 'V': 6e-6, 'C': 1e-19} if ng else {'s': 1e-19, 'V': 1e-10, 'C': 1e-19}
        )
        require(abs(a[k] - b[k]) <= tolerance[u], f'{k} meter {a[k]} disagrees with trace {b[k]}')


def reference(net, pdk, exe, saved):
    """Tighten until all final changes consume at most a tenth of each budget."""
    runs = []
    levels = [(3, 1e-6), (1, 1e-7), (0.25, 2e-8)]
    if net.name.startswith('sense'):
        # Regeneration magnifies tiny interpolation and integration errors.
        levels = [(0.25, 2e-8), (0.1, 5e-9), (0.05, 1e-9), (0.025, 5e-10)]
    if net.name == 'array16x12':
        # ngspice 47's tighter relative control can stall the initial DC
        # solve. Preserve the converged DC tolerance and reduce maximum steps.
        levels = [(3, 1e-5), (1, 1e-5), (0.25, 1e-5)]
    for step, rel in levels:
        source = net.ngspice(pdk, step, rel, trace=True)
        if saved:
            run = saved[len(runs)]
            require(run['sha256'] == sha256(source.encode()).hexdigest(), 'reference deck changed')
        else:
            run = execute(net, source, exe, True, True)
        runs.append(run)
        if len(runs) > 1:
            diff = compare(net, runs[-2]['values'], run['values'])
            if all(v['fraction'] <= 0.1 for v in diff.values()):
                return runs, diff
    raise ValueError(f'reference drift exceeds budget after two refinements: {diff}')


def candidate(net, pdk, ng, args, trace=False):
    if ng:
        return net.ngspice(pdk, args.ng_step, args.ng_rtol, trace=trace)
    return net.native(pdk, args.step, args.rtol, args.atol)


def quantities(net, values):
    data = dict(energy_j=-net.supply * values['qdd'], droop_v=net.supply - values['min_rail'])
    if net.name == 'clock':
        for edge, launch in [('fall', 430), ('rise', 1730)]:
            times = [v for key, v in values.items() if key.startswith(edge + '_out')]
            data[edge + '_skew_s'] = max(times) - min(times)
            data[edge + '_delay_s'] = max(times) - launch * 1e-12
    elif net.name == 'register':
        data['reset_delay_s'] = (
            max(v for k, v in values.items() if k.startswith('fall_out')) - 830e-12
        )
        data['set_delay_s'] = (
            max(v for k, v in values.items() if k.startswith('rise_out')) - 1830e-12
        )
    elif net.name == 'routes':
        data.update(peak_v=values['peak_victim'], trough_v=values['trough_victim'])
    elif net.name == 'ring':
        data['period_s'] = values['fall_y0_3'] - values['fall_y0_2']
    elif net.name == 'feedback':
        data.update(crossing_s=values['crossing'], end_v=values['settled'])
    elif net.name.startswith('sense'):
        data.update(
            winner='p' if values['final_yp'] > values['final_yn'] else 'n',
            deadline_margin_s=2050e-12 - values['valid'],
            quiet_margin_v=0.36 - values['glitch'],
            on_time=values['valid'] <= 2050e-12 and values['glitch'] < 0.36,
        )
    elif net.name.startswith('select'):
        delay = max(v for k, v in values.items() if k.startswith('rise_z')) - values['rise_a']
        data.update(delay_s=delay, select_min_v=values['min_sel'],
                    deadline_margin_s=440e-12 - delay, on_time=delay <= 440e-12)
    elif net.name.startswith('array'):
        data['write_delay_s'] = max(values['rise_q_0_0'], values['fall_qb_0_0']) - 800e-12
    return data


def candidate_design(name, pdk, args):
    if args.group_lanes:
        return DESIGNS[name](pdk, grouped=True)
    return DESIGNS[name](pdk)


def worker(args):
    name, engine = args.worker
    ng = engine == 'ngspice'
    pdk = PDK(args.root)
    net = candidate_design(name, pdk, args)
    source = candidate(net, pdk, ng, args)
    result = execute(net, source, getattr(args, engine).resolve(), ng)
    result['quantities'] = quantities(net, result['values'])
    result['worker_kib'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    # Each worker launches exactly one simulator. Child CPU includes
    # all its threads and excludes Python deck generation and reporting.
    child = resource.getrusage(resource.RUSAGE_CHILDREN)
    result['simulator_kib'] = child.ru_maxrss
    result['simulator_cpu_s'] = child.ru_utime + child.ru_stime
    print(json.dumps(result, allow_nan=False))


def benchmark(net, args, engine):
    start = time.perf_counter_ns()
    run = subprocess.run(
        [sys.executable, __file__, *sys.argv[1:], '--worker', net.name, engine],
        text=True,
        check=False,
        capture_output=True,
        timeout=330,
    )
    require(run.returncode == 0, run.stderr[-800:])
    result = json.loads(run.stdout)
    result['wall_s'] = (time.perf_counter_ns() - start) * 1e-9
    return result


def trial(net, args, pdk, prior):
    devices = sum(line[0] == 'M' for line in net.lines)
    rec = dict(fets=devices, elements=len(net.lines), runs={}, errors=[])
    for engine in ('ngspice', 'mirch'):
        if args.emit:
            source = candidate(net, pdk, engine == 'ngspice', args)
            (args.emit / f'{net.name}-{engine}.cir').write_text(source)
    try:
        # Keep the oracle explicit even when both candidates group identical lanes.
        full = DESIGNS[net.name](pdk) if args.group_lanes else net
        require(full.probes.keys() == net.probes.keys(), 'probe set changed')
        refs, diff = reference(full, pdk, args.ngspice.resolve(), prior)
        rec.update(reference=refs, drift=diff, quantities=quantities(net, refs[-1]['values']))
    except (ValueError, subprocess.TimeoutExpired) as exc:
        rec['errors'].append(f'reference: {exc}')
        return rec
    for i in range(args.repeat):
        order = ['mirch', 'ngspice'][:: (-1) ** i]
        for engine in order:
            if (engine == 'ngspice' and args.skip_ng) or (engine == 'mirch' and args.skip_mirch):
                continue
            ng = engine == 'ngspice'
            try:
                run = benchmark(net, args, engine)
                rec['runs'].setdefault(engine, []).append(run)
                errors = run['error'] = compare(net, run['values'], refs[-1]['values'])
                for key in ('winner', 'on_time'):
                    if key in rec['quantities'] and run['quantities'][key] != rec['quantities'][key]:
                        rec['errors'].append(
                            f"{engine} wrong {key} decision {run['quantities'][key]}"
                        )
                for u, data in errors.items():
                    if data['fraction'] > 1:
                        rec['errors'].append(f'{engine} {u} {data}')
                if i == 0 and not args.no_audit:
                    source = candidate(net, pdk, ng, args, trace=True)
                    audit = execute(net, source, getattr(args, engine).resolve(), ng, True)
                    check_audit(net, run['values'], audit['values'], ng)
                    run['audited_points'] = (
                        audit['stats'].get('points') if ng else audit['stats']['steps'] + 1
                    )
                if i:
                    require(
                        rec['runs'][engine][0]['values'] == run['values'], 'nondeterministic result'
                    )
            except (ValueError, OSError, KeyError, subprocess.TimeoutExpired) as exc:
                rec['errors'].append(f'{engine}: {exc}')
    return rec


def main(args):
    pdk = PDK(args.root)

    def identity():
        return {
            k: sha256(path.read_bytes()).hexdigest()
            for k, path in [
                ('manifest', MANIFEST),
                ('mirch', args.mirch),
                ('ngspice', args.ngspice),
            ]
        }

    hashes = identity()
    # Enough context to explain contention without publishing a host identity.
    environment = dict(
        python=sys.version.split()[0],
        platform=sys.platform,
        affinity_cpus=len(os.sched_getaffinity(0)) if hasattr(os, 'sched_getaffinity') else None,
    )
    output = dict(sha256=hashes, command=sys.argv, environment=environment, cases={})
    previous = {}
    if args.reuse:
        old = json.loads(args.reuse.read_text())
        require(
            all(hashes[k] == old['sha256'][k] for k in ['ngspice', 'manifest']), 'oracle changed'
        )
        previous = old['cases']
    if args.emit:
        args.emit.mkdir(parents=True)
    failed = 0
    with args.report.open('x') as f:
        for name in args.cases:
            prior = previous[name]['reference'] if args.reuse else None
            load_start = os.getloadavg()[0] if hasattr(os, 'getloadavg') else None
            rec = trial(candidate_design(name, pdk, args), args, pdk, prior)
            if load_start is not None:
                rec['load_1m'] = [load_start, os.getloadavg()[0]]
            output['cases'][name] = rec
            if rec['errors']:
                failed += 1
                print(name, rec['errors'][0], file=sys.stderr, flush=True)
            if args.show:
                for engine, runs in rec['runs'].items():
                    t = statistics.median(run['wall_s'] for run in runs)
                    errors = runs[0]['error']
                    print(
                        name,
                        engine,
                        f'{t:.5f}s',
                        {k: round(d['fraction'], 5) for k, d in errors.items()},
                        flush=True,
                    )
        print(json.dumps(output, allow_nan=False), file=f)
    require(identity() == hashes, 'executable changed during comparison')
    return int(bool(failed))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--mirch', type=Path, required=True)
    parser.add_argument('--ngspice', type=Path, required=True)
    parser.add_argument('--report', type=Path, required=True)
    parser.add_argument(
        '--reuse', type=Path, help='previous JSON with matching ngspice trace results'
    )
    parser.add_argument('--emit', type=Path, help='new directory for both engines’ input decks')
    parser.add_argument('--cases', nargs='+', choices=DESIGNS, default=['clock', 'register'])
    parser.add_argument('--repeat', type=int, default=1)
    parser.add_argument('--group-lanes', action='store_true',
                        help='group identical lanes of select buses in both candidate decks')
    parser.add_argument(
        '--no-audit', action='store_true', help='skip separate event and meter check'
    )
    engines = parser.add_mutually_exclusive_group()
    engines.add_argument('--skip-ng', action='store_true', help='run only the Mirch candidate')
    engines.add_argument('--skip-mirch', action='store_true', help='run only the ngspice candidate')
    parser.add_argument('--show', action='store_true')
    parser.add_argument('--step', type=float, default=25, help='Mirch step cap in ps')
    parser.add_argument('--rtol', type=float, default=0.01)
    parser.add_argument('--atol', type=float, default=0.0005)
    parser.add_argument('--ng-step', type=float, default=50, help='ngspice step cap in ps')
    parser.add_argument('--ng-rtol', type=float, default=1e-5)
    parser.add_argument('--worker', nargs=2, help=argparse.SUPPRESS)
    args = parser.parse_args()
    if any(
        not math.isfinite(x) or x <= 0
        for x in (args.step, args.rtol, args.atol, args.ng_step, args.ng_rtol)
    ):
        parser.error('step sizes and tolerances must be positive and finite')
    if args.group_lanes and any(not name.startswith('select') for name in args.cases):
        parser.error('--group-lanes supports only select buses')
    if args.repeat < 1 or len(set(args.cases)) != len(args.cases):
        parser.error('need positive repeat count and unique designs')
    try:
        sys.exit((worker if args.worker else main)(args))
    except (OSError, ValueError, KeyError) as exc:
        sys.exit(str(exc))
