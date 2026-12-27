"""Time a fresh native sizing script and check every row outside the timer."""
from argparse import ArgumentParser
from hashlib import sha256
from itertools import zip_longest
from pathlib import Path
import json
import math
import os
import statistics
import struct
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[2]
BIN = ROOT / 'out'
ROW = struct.Struct('=10d')
ENGINES = ['generic', 'scalar', 'replay', 'table']


def command(*args):
    return subprocess.check_output(args, text=True).strip()


def digest(blob):
    return sha256(blob).hexdigest()


def execute(args):
    start = time.perf_counter_ns()
    with subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as proc:
        data = proc.stdout.read()
        _, status, usage = os.wait4(proc.pid, 0)
        proc.returncode = os.waitstatus_to_exitcode(status)
        details = proc.stderr.read().decode()
    elapsed = time.perf_counter_ns()-start
    if proc.returncode:
        raise RuntimeError(f'{args} exited {proc.returncode} {details[:1000]}')
    computed, reused, evaluations = map(int, details.split())
    return data, dict(wall_ns=elapsed, rss_kib=usage.ru_maxrss, sha256=digest(data),
                      computed=computed, reused=reused, evaluated=evaluations)


def score(actual, reference):
    # Frozen measurement budgets from bench/cell/check.py.
    peak = [0.]*4
    worst = 0.
    case = 0
    for i, (a, b) in enumerate(zip_longest(ROW.iter_unpack(actual), ROW.iter_unpack(reference))):
        if a is None or b is None or not all(map(math.isfinite, a+b)):
            raise ValueError(f'nonfinite or missing row {i}')
        errors = (
            abs(a[1]-b[1]) / (1e-12+.005*abs(b[1]-1.05e-9)),
            abs((a[2]-a[0])-(b[2]-b[0])) / (1e-12+.005*abs(b[2]-b[0])),
            1.8*abs(a[3]-b[3]) / (1e-17+.018*abs(b[3])),
            max(abs(a[j]-b[j]) for j in range(4, 10)) / .001)
        peak = list(map(max, errors, peak))
        if max(errors) > worst:
            worst = max(errors)
            case = i
    return dict(worst=worst, row=case, delay=peak[0], slew=peak[1], energy=peak[2], rails=peak[3])


def run(options):
    output = options.output.resolve()
    os.chdir(ROOT)
    output.mkdir(parents=True, exist_ok=True)
    paths = ['out/feed-run', 'out/feed-ref', 'examples/cell/chain.cir', 'bench/feed/run.cpp',
             'bench/feed/oracle.cpp']
    hashes = {p: digest(Path(p).read_bytes()) for p in paths}
    meta = dict(revision=command('git','rev-parse','HEAD'), command=sys.argv,
                compiler=command(os.getenv('CXX','c++'),'--version').splitlines()[0],
                hashes=hashes, workload=options.sweep, count=options.count, repeats=options.repeat)
    errors = []
    gold = []
    for steps in (5, 10):
        data = subprocess.check_output([BIN/'feed-ref', str(options.count), options.sweep, str(steps)])
        if len(data) != ROW.size*options.count:
            raise RuntimeError('reference did not emit all rows')
        (output/f'gold-{steps}.bin').write_bytes(data)
        gold.append(data)
    meta['refinement'] = score(*gold)
    if meta['refinement']['worst'] > .1:
        errors.append(f'reference failed to settle {meta["refinement"]}')
    trials = []
    for repeat in range(options.repeat):
        for engine in options.engines[::(-1)**repeat]:
            args = [BIN/'feed-run', engine, str(options.count), options.sweep]
            trial = dict(engine=engine, repeat=repeat)
            trials.append(trial)
            try:
                raw, timed = execute(args)
                trial.update(timed)
                if len(raw) != ROW.size*options.count:
                    raise RuntimeError('truncated binary output')
                (output/f'{engine}-{repeat}.bin').write_bytes(raw)
            except RuntimeError as exc:
                trial['failure'] = str(exc)
                errors.append(str(exc))
    seen = {}
    for trial in trials:
        if 'failure' in trial:
            continue
        engine = trial['engine']
        if trial['sha256'] not in seen:
            raw = (output/f'{engine}-{trial["repeat"]}.bin').read_bytes()
            seen[trial['sha256']] = score(raw, gold[1])
        trial['errors'] = seen[trial['sha256']]
        if trial['errors']['worst'] > 1:
            errors.append(f'{engine} {trial["errors"]}')
    if any(digest(Path(p).read_bytes()) != h for p,h in hashes.items()):
        errors.append('input or executable changed during run')
    summary = {}
    for engine in options.engines:
        runs = [r for r in trials if r['engine']==engine and 'errors' in r]
        if runs:
            times = [r['wall_ns']/1e6 for r in runs]
            summary[engine] = dict(median_ms=statistics.median(times), range_ms=[min(times),max(times)],
                                   peak_kib=max(r['rss_kib'] for r in runs),
                                   worst=max(r['errors']['worst'] for r in runs))
    meta.update(trials=trials, failures=errors, summary=summary)
    (output/'summary.json').write_text(json.dumps(meta, indent=2, allow_nan=False)+'\n')
    if errors:
        sys.exit(f'{errors[0]}\nReplay with {sys.executable} {" ".join(sys.argv)}')


if __name__=='__main__':
    p = ArgumentParser(description=__doc__)
    p.add_argument('--count', type=int, default=1000)
    p.add_argument('--repeat', type=int, default=3)
    p.add_argument('--engines', nargs='+', choices=ENGINES, default=ENGINES)
    p.add_argument('--sweep', choices=['width','load'], default='width')
    p.add_argument('--output', type=Path, default=BIN/'feed-report')
    args = p.parse_args()
    if args.count<2 or args.repeat<1 or len(args.engines)!=len(set(args.engines)):
        p.error('Use >=2 rows, >=1 trial, and distinct engines.')
    run(args)
