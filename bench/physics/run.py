"""Measure the cost of expressing a fixed capacitor through the moving-C law."""

import argparse
import json
import math
from pathlib import Path
import resource
from statistics import median
import subprocess
from tempfile import TemporaryDirectory
from time import perf_counter


def measure(exe, size, moving, script):
    start = perf_counter()
    card = 'c0=1p c1=1p t1=1u' if moving else '1p'
    lines = ['V1 rail 0 PWL(0 0 1u 1)']
    lines += [f'C{i} rail 0 {card}' for i in range(size)]
    solve = ['.tran to=1u maxstep=50n rtol=1e-6 atol=1e-9', '.measure q i(V1) integral']
    args = [exe, '--generic']
    cases = [('cold base.cir', size)]
    with TemporaryDirectory() as work:
        def write(name, extra):
            (Path(work) / name).write_text('\n'.join(lines + extra + solve) + '\n')

        write('base.cir', [])
        if script:
            args.extend(['--batch', '--reuse'])
            for i in range(2, 10):
                change = f'C0.c0={i}p C0.c1={i}p' if moving else f'C0.c={i}p'
                cases.append((f'sweep{i} - {change}', size+i-1))
            # One new voltage rail and one more capacitor to it. A fixed
            # voltage offset leaves each plate's change in voltage at 1 V.
            write('edit.cir', ['V2 other 0 .25', f'Cextra rail other {card}'])
            cases.append(('edit edit.cir', size+1))
            batch = ''.join(f'{line}\n' for line, _ in cases)
        else:
            args.append('base.cir')
            batch = None
        p = subprocess.run(args, cwd=work, input=batch, text=True,
                           capture_output=True, timeout=30)
        if p.returncode:
            raise RuntimeError((args, batch, p.stderr, p.stdout[:500]))
        rows = [json.loads(line) for line in p.stdout.splitlines()]
        errors = []
        for row, (line, total_pf) in zip(rows, cases, strict=True):
            if row['status'] != 'ok' or (script and row['case'] != line.split()[0]):
                raise RuntimeError((line, row))
            q = row['results']['q']
            error = abs(q['value'] + total_pf * 1e-12)
            if q['unit'] != 'C' or not math.isfinite(error) or error > 1e-20:
                raise RuntimeError((line, q, error))
            errors.append(error)
        newton = sum(row['stats']['newton'] for row in rows)
        rebind = sum(row['stats']['elaboration'] == 'rebind' for row in rows)
    return perf_counter() - start, max(errors), newton, rebind


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mirch', type=Path, default=Path('out/mirch'))
    parser.add_argument('--size', type=int, default=128)
    parser.add_argument('--repeats', type=int, default=5)
    opts = parser.parse_args()
    if min(opts.repeats, opts.size) < 1:
        parser.error('size and repeats must be positive')
    exe = opts.mirch.resolve()
    report = dict(size=opts.size, repeats=opts.repeats)
    for script, name in enumerate(('cold', 'script')):
        samples = {False: [], True: []}
        for n in range(opts.repeats):
            for ir in (bool(n % 2), not n % 2):
                samples[ir].append(measure(exe, opts.size, ir, script))
        for ir, runs in samples.items():
            wall, errors, newton, rebinds = zip(*runs)
            key = name + ('_moving' if ir else '_ordinary')
            report[key] = dict(median_seconds=median(wall), seconds=wall,
                               max_error_c=max(errors), median_newton=median(newton),
                               median_rebinds=median(rebinds))
    # Linux high-water mark for any child, including launch.
    report['max_child_rss_kib'] = resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss
    print(json.dumps(report))


if __name__ == '__main__':
    main()
