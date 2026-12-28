"""Replay SKY130 cells in ngspice and Mirch. Write full-precision JSON Lines."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import asdict
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import time

from cases import cases, deck
from measure import compare, measure
from sky130 import MANIFEST, PDK, require


def digest(content):
    return hashlib.sha256(content).hexdigest()


def verify_models(pdk, c, text):
    require('BSIM4v5 models' in text, 'expected ngspice BSIM4v5 dispatch')
    tags = 'nn' if c.mirror else ''.join(d.tag for d in pdk.devices[c.cell])*c.stages
    for key in ('wmin', 'wmax', 'lmin', 'lmax', 'rbodymod'):
        fields = re.findall(r'^\s*'+key+r'\s+(.+)$', text, re.M)
        actual = sorted(float(x) for values in fields for x in values.split())
        expected = sorted(float(pdk.cards[c.corner, t].fields[key]) for t in tags)
        require(actual == expected, f'ngspice {key}: {actual}, expected {expected}')


def raw_wave(path, c):
    values = {k: [] for k in ['time', *c.signals]}
    with path.open() as data:
        for row in data:
            for series, field in zip(values.values(), row.split(), strict=True):
                series.append(float(field))
    return values


def native_wave(path, c):
    values = {k: [] for k in ['time', *c.signals]}
    with path.open() as data:
        rows = csv.reader(data)
        header = [k.lower() for k in next(rows)]
        indices = [header.index(k) for k in ['time', *c.signals.values()]]
        for row in rows:
            for series, i in zip(values.values(), indices):
                series.append(float(row[i]))
    return values


def simulate(pdk, c, engine, exe, source, *, strict=False):
    native = engine == 'mirch'
    options = ([] if c.mirror else ['--trace', 'wave']) if native else ['-n', '-b']
    with TemporaryDirectory() as work:
        path = Path(work)
        (path/'case.cir').write_text(source)
        env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', OMP_THREAD_LIMIT='1')
        run = subprocess.run([exe, *options, 'case.cir'], cwd=work, capture_output=True,
                             text=True, timeout=60, env=env)
        log = run.stderr + run.stdout
        require(run.returncode == 0, f'exit {run.returncode} {log[:1400]}')
        readings = None
        if native:
            report = json.loads(run.stdout)
            require(report['status'] == report['solve'] == 'ok', report)
            readings = report['results']
            if c.mirror:
                wave = {}
                for k in c.signals:
                    item = readings[k]
                    require(item['status'] == 'ok' and item['unit'] == ('V' if k == 'gate' else 'A'), item)
                    wave[k] = [item['value']]
            else:
                wave = native_wave(path/'wave', c)
        else:
            problem = re.search(r'^.*(?:warning:|error:|unrecognized|unknown parameter|aborted).*$', log, re.I | re.M)
            if problem:
                raise ValueError(problem[0])
            require('Using KLU' in log and (path/'wave').is_file(), log[-1300:])
            if engine == 'raw':
                verify_models(pdk, c, log)
            wave = raw_wave(path/'wave', c)
        projected = native and not c.mirror and report['stats']['method'] in ('bdf', 'trap')
        result, details = measure(c, wave, readings, projected=projected)
        if strict and projected:
            for key, gap in details['meter_trace_C'].items():
                require(abs(gap) <= 1e-20, f'{key} refined meter/trace gap {gap} C')
        if native:
            details['stats'] = report['stats']
        return dict(result=result, **details)


def run_case(job):
    pdk, i, c, args, saved = job
    key = f'{i:04d}_{c.label}'
    row = dict(id=key, case=asdict(c), errors=[], runs={})
    modes = ['raw', 'flat'] + ([] if c.mirror else ['fine', 'ultra'])
    if args.mirch or args.emit_only:
        modes.append('mirch')
    if args.xyce and i == 0:
        modes.append('xyce')
    for engine in modes:
        if engine == 'ultra' and max(row.get('coarse', {}).values(), default=0) <= .1:
            continue
        entry = row['runs'][engine] = {}
        source = deck(pdk, c, engine, fine=engine == 'fine', step=args.step,
                      rtol=args.rtol, atol=args.atol)
        entry['sha256'] = digest(source.encode())
        if args.emit:
            (args.emit/f'{key}_{engine}.cir').write_text(source)
        if args.emit_only:
            continue
        if engine == 'xyce':
            entry.update(xyce_probe(args.xyce, source))
            continue
        if engine != 'mirch' and saved and engine in saved['runs']:
            old = saved['runs'][engine]
            require(entry['sha256'] == old['sha256'] and 'result' in old,
                    f'cannot reuse {key}/{engine}, rerun without --reuse')
            entry.update(old)
        else:
            exe = args.mirch if engine == 'mirch' else args.ngspice
            try:
                start = time.monotonic()
                entry.update(simulate(pdk, c, engine, exe, source))
                if 'meter' in entry:
                    # Keep the full trace result and compare both paths to
                    # the independent reference. The six anchor circuits
                    # must also pass the original absolute charge check on
                    # a finer grid using the same integrator.
                    if args.suite == 'anchor':
                        method = entry['stats']['method']
                        refined = deck(pdk, c, engine, step=min(2., args.step),
                                       rtol=min(1e-6, args.rtol), atol=min(1e-8, args.atol))
                        refined = refined.replace('.tran ', f'.tran method={method} ')
                        if args.emit:
                            (args.emit/f'{key}_trace_refinement.cir').write_text(refined)
                        audit = row['runs']['trace_refinement'] = dict(sha256=digest(refined.encode()))
                        audit.update(simulate(pdk, c, engine, exe, refined, strict=True))
                        require(audit['stats']['method'] == method, 'refinement changed solver')
                entry['elapsed_s'] = time.monotonic()-start
            except (ValueError, KeyError, OSError, IndexError, subprocess.TimeoutExpired) as e:
                row['errors'].append(f'{engine}: {e}')
        if engine == 'fine' and 'result' in entry and 'result' in row['runs']['flat']:
            row['coarse'] = compare(row['runs']['flat']['result'], entry['result'])
    reference = 'flat' if c.mirror else 'ultra' if 'ultra' in row['runs'] else 'fine'
    row['reference'] = reference
    gold = row['runs'][reference].get('result')
    if gold is not None and c.liberty:
        row['liberty_delta_s'] = {k: gold[k]-v for k, v in c.liberty.items()}
    checks = [('lowering', 'flat', 'raw', .1), ('mirch', 'mirch', reference, 1.)]
    if 'meter' in row['runs'].get('mirch', {}):
        checks.append(('meter', 'mirch', reference, 1.))
    if 'trace_refinement' in row['runs']:
        checks.append(('trace_refinement', 'trace_refinement', reference, 1.))
    if not c.mirror:
        prior = 'fine' if reference == 'ultra' else 'flat'
        checks.append(('refinement', prior, reference, .1))
    for label, a, b, limit in checks:
        test, ref = [row['runs'].get(engine, {}).get('result') for engine in (a, b)]
        if test and ref:
            if label == 'meter':
                test = row['runs']['mirch']['meter']
                ref = {k: ref[k] for k in test}
            errors = compare(test, ref)
            row[label] = errors
            worst = max(errors, key=errors.get)
            if errors[worst] > limit:
                row['errors'].append(f'{label}: {worst} used {errors[worst]:.5g} budgets, limit {limit}')
    return row


def xyce_probe(exe, source):
    """Keep an unsupported revision visible. Never use the substitute as gold."""
    with TemporaryDirectory() as work:
        (Path(work)/'test.cir').write_text(source)
        log = subprocess.run([exe, 'test.cir'], cwd=work, text=True, timeout=60,
                             stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        return dict(exit=log.returncode, diagnostic=log.stdout[:2000], status='compatibility_probe')


def arguments():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--ngspice', type=Path, help='ngspice 47 executable')
    parser.add_argument('--mirch', type=Path, help='Mirch with BSIM4v5 enabled')
    parser.add_argument('--xyce', type=Path, help='compatibility probe on the first inverter')
    parser.add_argument('--suite', choices=('smoke', 'anchor', 'mirror', 'chain', 'liberty', 'nand'),
                        default='smoke')
    parser.add_argument('--report', type=Path, required=True, help='new JSON Lines result file')
    parser.add_argument('--reuse', type=Path, help='reuse matching ngspice results from a previous report')
    parser.add_argument('--show', action='store_true')
    parser.add_argument('--emit', type=Path, help='new directory for generated decks outside the repository')
    parser.add_argument('--emit-only', action='store_true')
    parser.add_argument('--jobs', type=int, default=1)
    parser.add_argument('--start', type=int, default=0)
    parser.add_argument('--limit', type=int)
    parser.add_argument('--step', type=float, default=10, help='Mirch maximum step in ps')
    parser.add_argument('--rtol', type=float, default=1e-4, help='Mirch transient rtol')
    parser.add_argument('--atol', type=float, default=1e-6, help='Mirch transient atol')
    args = parser.parse_args()
    if args.emit_only and not args.emit:
        parser.error('--emit-only requires --emit')
    if not args.emit_only and not args.ngspice:
        parser.error('provide --ngspice')
    if args.emit_only and args.reuse:
        parser.error('cannot combine --emit-only and --reuse')
    if args.xyce and (args.start or args.suite not in ('anchor', 'smoke')):
        parser.error('--xyce requires the first anchor or smoke case')
    return args


def tally(summary, row):
    """Retain replay IDs alongside maxima. Failed cases still count toward coverage."""
    summary['extra_refinements'] += row['reference'] == 'ultra'
    for name in ('lowering', 'refinement', 'mirch', 'meter', 'trace_refinement'):
        for probe, ratio in row.get(name, {}).items():
            current = summary['worst'].get(name)
            if current is None or ratio > current['fraction']:
                summary['worst'][name] = dict(id=row['id'], probe=probe, fraction=ratio)
    if 'mirch' not in row:
        return
    summary['compared'] += 1
    reference = row['runs'][row['reference']]['result']
    result = row['runs']['mirch']['result']
    for probe in reference:
        error = abs(result[probe]-reference[probe])
        current = summary['absolute_si'].get(probe)
        if current is None or error > current['error']:
            summary['absolute_si'][probe] = dict(id=row['id'], error=error)


def run(args):
    start = time.monotonic()
    pdk = PDK(args.root)
    hashes = {'manifest': digest(MANIFEST.read_bytes())}
    for engine in ('ngspice', 'mirch', 'xyce'):
        path = getattr(args, engine)
        if path:
            setattr(args, engine, path.resolve())
            hashes[engine] = digest(path.read_bytes())
    saved = {}
    if args.reuse:
        with args.reuse.open() as f:
            meta = json.loads(next(f))
            for k in ('manifest', 'ngspice'):
                require(hashes[k] == meta['sha256'][k], f'{k} hash mismatch')
            for line in f:
                row = json.loads(line)
                if 'id' in row:
                    saved[row['id']] = row
    indices = list(enumerate(cases(pdk, args.suite)))[args.start:]
    if args.limit is not None:
        indices = indices[:args.limit]
    require(indices and args.start >= 0 and args.jobs >= 1 and (args.limit is None or args.limit > 0),
            'invalid case range or worker count')
    if args.emit:
        args.emit.mkdir(parents=True)

    def jobs():
        for i, c in indices:
            key = f'{i:04d}_{c.label}'
            require(not args.reuse or key in saved, f'missing {key} in {args.reuse}')
            yield pdk, i, c, args, saved.get(key)

    summary = dict(count=len(indices), failures=0, compared=0, extra_refinements=0,
                   worst={}, absolute_si={})
    with args.report.open('x') as out, ProcessPoolExecutor(args.jobs) as pool:
        def save(value):
            print(json.dumps(value, allow_nan=False), file=out, flush=True)
        save(dict(suite=args.suite, sha256=hashes, args=vars(args) | {
            k: str(v) for k, v in vars(args).items() if isinstance(v, Path)}))
        for row in pool.map(run_case, jobs()):
            save(row)
            tally(summary, row)
            if row['errors']:
                summary['failures'] += 1
                if summary['failures'] == 1:
                    print(row['id'], row['errors'][0], file=sys.stderr)
            if args.show:
                for engine, entry in row['runs'].items():
                    print(row['id'], engine, entry.get('result', entry.get('diagnostic', '')))
                if 'liberty_delta_s' in row:
                    print(row['id'], 'ngspice minus Liberty (s)', row['liberty_delta_s'])
        save(dict(**summary, elapsed_s=time.monotonic()-start))
    failures = summary['failures']
    if failures:
        print(f'{failures}/{len(indices)} failed. See {args.report}', file=sys.stderr)
    return int(failures != 0)


if __name__ == '__main__':
    try:
        sys.exit(run(arguments()))
    except (OSError, ValueError) as e:
        sys.exit(str(e))
