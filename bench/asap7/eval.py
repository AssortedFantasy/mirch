"""Check exact stationary SDIRK reuse on BSIM-CMG 107 and time complete CLI scripts."""
import argparse
import filecmp
from hashlib import sha256
from itertools import zip_longest
import json
from pathlib import Path
from statistics import median
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

if not __package__:
    sys.path.insert(0, str(Path(__file__).resolve().parents[2]))
from bench.asap7 import cards
from models.osdi.build107 import MODULE
from tools.pdk import KITS, example


def deck(case, control=False):
    # Zero current leaves the physical circuit and every unknown unchanged.
    # Explicit time dependence in an I source disables the stationary path.
    extra = 'guard = I(rail, 0, pwl(0s, 0A, 105ns, 0A))\n' if control else ''
    if case == 'distinct':
        devices = '\n'.join(f'M{n} p g 0 0 nmos_rvt nfin={n}' for n in range(1, 17))
        guard = 'Iguard p 0 PWL(0 0 105n 0)\n' if control else ''
        return f""".include process.inc
Vdd p 0 .7
Vg g 0 0
{devices}
{guard}.temp 25
.tran to=1n maxstep=5p
.measure charge i(Vdd) integral
.end
"""
    if case == 'sine':
        guard = 'Iguard p 0 PWL(0 0 105n 0)\n' if control else ''
        return f""".include process.inc
Vdd p 0 .7
Vg g 0 SIN(.35 .35 100Meg)
M1 d g 0 0 nmos_rvt nfin=3
M2 d g p p pmos_rvt nfin=3
Cl d 0 5f
{guard}.temp 25
.tran to=2n maxstep=5p
.measure output v(d) at=2n
.measure charge i(Vdd) integral
.end
"""
    design = example(KITS['asap7'])
    if case == 'idle':
        design = design.replace('500ps', '50ns').replace('5ns', '105ns')
        design = design.replace('at(step.v(out), 2ns)', 'at(step.v(out), 51ns)')
    elif case == 'busy':
        design = design.replace('500ps', '50ps').replace('2ns', '300ps').replace('5ns', '800ps')
    elif case == 'piecewise':
        design = design.replace('pulse(0V, supply, 500ps, 50ps, 50ps, 2ns, 5ns)',
                                'pwl(0s, 0V, 500ps, 0V, 550ps, supply, 2550ps, supply, 2600ps, 0V)')
    elif case == 'edit':
        extra += 'parasitic = C(out, rail, 1fF)\n'
    elif case != 'default':
        raise ValueError(case)
    return design.replace('experiment switching', extra + 'experiment switching')


def run(args, work, solver, case, control=False, trace=None, timed=False):
    start = perf_counter()
    (work / 'process.inc').write_text(cards.library(args.root, 'tt'))
    cmd = [solver, '--osdi', args.model]
    lines = None
    if case == 'script':
        for name in ['busy', 'idle', 'default', 'edit']:
            (work / (name+'.mi')).write_text(deck(name, control))
        lines = ('short busy.mi\nlong idle.mi\nbase default.mi\nresize - pull_down.nfin=4\n'
                 'undo -\nedit edit.mi\nagain busy.mi\n')
        cmd += ['--batch', '--reuse']
    else:
        name = 'case.cir' if case in ('sine', 'distinct') else 'case.mi'
        (work / name).write_text(deck(case, control))
        cmd += [name]
        if trace:
            cmd += ['--trace', trace]
    if timed:
        cmd = ['/usr/bin/time', '-f', '%M', '-o', 'rss.kib', *cmd]
    job = subprocess.run(cmd, cwd=work, input=lines, text=True, capture_output=True, timeout=60)
    if job.returncode:
        raise ValueError(f'{case} {solver} status {job.returncode} {job.stderr[:500]}')
    rows = [json.loads(s) for s in job.stdout.splitlines()]
    for row in rows:
        if row['status'] != 'ok' or 'charge' not in row['results']:
            raise ValueError(f"{case} failed {row}")
    if lines:
        if [r['case'] for r in rows] != [s.split()[0] for s in lines.splitlines()]:
            raise ValueError('missing or reordered batch results')
        for a, b in ((0, 6), (2, 4)):
            if rows[a]['results'] != rows[b]['results']:
                raise ValueError(f"stale data at {rows[b]['case']}")
    elif len(rows) != 1:
        raise ValueError(f'{case} expected one result')
    return rows, perf_counter() - start


def counts(rows):
    return {key: sum(row['stats'][key] for row in rows) for key in ('steps', 'rejected', 'newton')}


def check(case, actual, expected):
    for got, want in zip(actual, expected, strict=True):
        for name, value in want['results'].items():
            if got['results'].get(name) != value:
                raise ValueError(f"{case} {got['case']} {name} expected {value}, got {got['results'].get(name)}")
        for field in ('steps', 'rejected'):
            if got['stats'][field] != want['stats'][field]:
                raise ValueError(f"{case} {got['case']} changed {field}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('root', 'mirch', 'model'):
        parser.add_argument(name, type=lambda p: Path(p).resolve())
    parser.add_argument('--reference', type=lambda p: Path(p).resolve(),
                        help='same revision built without stationary stage reuse')
    parser.add_argument('--repeats', type=int, default=0, help='print interleaved end-to-end timings')
    args = parser.parse_args()
    if args.repeats < 0:
        parser.error('repeats must be nonnegative')
    cards.files(args.root)
    if sha256(args.model.read_bytes()).hexdigest() != MODULE:
        parser.error('expected the pinned BSIM-CMG 107 OSDI module')
    with TemporaryDirectory() as tmp:
        work = Path(tmp)
        for case in ('busy', 'idle', 'default', 'piecewise', 'sine', 'distinct', 'script'):
            a = work / (case+'-a.csv') if case != 'script' else None
            b = work / (case+'-b.csv') if case != 'script' else None
            expected, _ = run(args, work, args.mirch, case, control=True, trace=a)
            actual, _ = run(args, work, args.mirch, case, trace=b)
            check(case, actual, expected)
            if a and not filecmp.cmp(a, b, shallow=False):
                with a.open() as control, b.open() as candidate:
                    for i, (old, new) in enumerate(zip_longest(control, candidate), start=1):
                        if old != new:
                            raise ValueError(f'{case} trace line {i} expected {old!r}, got {new!r}')
            work_counts = counts(actual)
            if case == 'idle' and work_counts['newton'] >= counts(expected)['newton']:
                raise ValueError('idle trial missed stationary stages')
            if case == 'sine' and work_counts != counts(expected):
                raise ValueError('sine drive took a stationary shortcut')
            if not args.repeats or case in ('piecewise', 'sine'):
                continue
            solvers = {'candidate': args.mirch}
            if args.reference:
                solvers['reference'] = args.reference
            times = {key: [] for key in solvers}
            rss = {key: 0 for key in solvers}
            for i in range(args.repeats):
                for key in list(solvers)[::1 if i % 2 else -1]:
                    rows, wall = run(args, work, solvers[key], case, timed=True)
                    rss[key] = max(rss[key], int((work / 'rss.kib').read_text()))
                    check(case, rows, expected)
                    times[key].append(wall)
            print(json.dumps(dict(case=case, candidate=work_counts, control=counts(expected),
                                  seconds=times, median={k: median(v) for k, v in times.items()},
                                  max_child_rss_kib=rss)),
                  flush=True)


if __name__ == '__main__':
    main()
